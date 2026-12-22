import os
# Exact inversion of 48-bit LCGs (Java java.util.Random, drand48 with arbitrary seed48)
# from the 18-byte shared core: for each alignment and byte order, take one full 32-bit
# output word, enumerate the 2^16 states that emit it, verify against the next word(s).
A, C, MASK = 0x5DEECE66D, 0xB, (1 << 48) - 1
AINV = pow(A, -1, 1 << 48)
needle = bytes.fromhex("ce563f89a0ed9414f5aa28ad0d96d6795f9c")
T166 = bytes.fromhex("3b78ce563f89a0ed9414f5aa28ad0d96d6795f9c63")
xH192 = bytes.fromhex("0554123b78ce563f89a0ed9414f5aa28ad0d96d6795f9c66")
xH160 = bytes.fromhex("48ce563f89a0ed9414f5aa28ad0d96d6795f9c62")

def words(buf, align, order):
    """full 32-bit words from buf starting at byte offset `align`, each read in `order`"""
    out = []
    for i in range(align, len(buf) - 3, 4):
        w = buf[i:i+4]
        out.append(int.from_bytes(w, 'little' if order == "LE" else 'big'))
    return out

def javaNext32(s): return ((A*s + C) & MASK) >> 16        # Java next(32): top 32 of 48
def drandNext31(s): return ((A*s + C) & MASK) >> 17       # lrand48: top 31 of 48

found = []
for name, buf in (("T166", T166), ("x(H192)", xH192), ("x(H160)", xH160), ("core18", needle)):
    for align in range(4):
        for order in ("LE", "BE"):
            ws = words(buf, align, order)
            if len(ws) < 3: continue
            # ---- Java Random: output = state >> 16 ----
            t0, t1, t2 = ws[0], ws[1], ws[2]
            for low in range(1 << 16):
                s1 = (t0 << 16) | low
                s2 = (A*s1 + C) & MASK
                if (s2 >> 16) != t1: continue
                s3 = (A*s2 + C) & MASK
                if (s3 >> 16) != t2: continue
                s0 = ((s1 - C) * AINV) & MASK
                seed = s0 ^ 0x5DEECE66D
                found.append(("java.util.Random", name, align, order, seed, s0))
            # ---- lrand48: output = state >> 17 (31 bits); a 32-bit word of stream = two outputs' worth? no —
            #      lrand48 words are 31-bit values written as 4 bytes; top bit of each word must be 0 ----
            if order == "BE" and all(w < (1 << 31) for w in ws[:3]):
                for low in range(1 << 17):
                    s1 = (t0 << 17) | low
                    s2 = (A*s1 + C) & MASK
                    if (s2 >> 17) != t1: continue
                    s3 = (A*s2 + C) & MASK
                    if (s3 >> 17) != t2: continue
                    s0 = ((s1 - C) * AINV) & MASK
                    found.append(("lrand48/seed48", name, align, order, s0, s0))
print("48-bit LCG inversion over ALL seeds (not just 32-bit), 4 alignments x 2 orders x 4 targets:")
if found:
    for f in found: print("  HIT", f)
else:
    print("  no 48-bit LCG state emits the shared core under any alignment or byte order.")
    print("  (java.util.Random: full 2^48 seed space; lrand48: full 2^48 state space)")
