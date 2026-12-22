import os
import json, hashlib
D = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data.json")))
T166 = int(D["T166"],16); B = int(D["B"],16)
xH192 = int(D["k1"]["192"]["Hx"],16); xH160 = int(D["k1"]["160"]["Hx"],16)

# ---------- 1. Berlekamp–Massey linear complexity ----------
def bm(bits):
    n = len(bits); c = [0]*n; b = [0]*n; c[0] = b[0] = 1
    L = 0; m = -1
    for i in range(n):
        d = bits[i]
        for j in range(1, L+1): d ^= c[j] & bits[i-j]
        if d:
            t = c[:]
            for j in range(n - i + m):
                if j + i - m < n: c[j + i - m] ^= b[j]
            if 2*L <= i: L, m, b = i + 1 - L, i, t
    return L
print("=== 1. Linear complexity (LFSR test). Random expectation ~ n/2 ===")
for nm, v, n in (("T166", T166, 166), ("B", B, 152), ("x(H192)", xH192, 187), ("x(H160)", xH160, 160)):
    bits = [(v >> i) & 1 for i in range(n)]
    print(f"  {nm:8s} n={n:3d}  L = {bm(bits):3d}  (n/2 = {n/2:.0f})   "
          f"{'<-- LOW: LFSR-like' if bm(bits) < 0.4*n else 'random-like'}")
    bitsR = bits[::-1]
    print(f"  {'':8s} reversed  L = {bm(bitsR):3d}")

# ---------- 2. Arbitrary full-state LCG recovery ----------
print("\n=== 2. Full-state LCG with ANY (a,c): recover from 3 words, verify on the rest ===")
def wordsOf(v, nbits, wsize, order):
    bs = v.to_bytes((nbits+7)//8, 'big')
    out = []
    for al in range(wsize//8):
        ws = []
        for i in range(al, len(bs) - wsize//8 + 1, wsize//8):
            ws.append(int.from_bytes(bs[i:i+wsize//8], 'little' if order=="LE" else 'big'))
        if len(ws) >= 4: out.append((al, ws))
    return out
hits = 0
for nm, v, n in (("T166", T166, 168), ("x(H192)", xH192, 192), ("x(H160)", xH160, 160)):
    for wsize in (32, 16, 24):
        M = 1 << wsize
        for order in ("BE", "LE"):
            for al, ws in wordsOf(v, n, wsize, order):
                for direction, seq in (("fwd", ws), ("rev", ws[::-1])):
                    d0 = (seq[1] - seq[0]) % M; d1 = (seq[2] - seq[1]) % M
                    if d0 == 0: continue            # constant sequence: not an LCG of interest
                    val = (d0 & -d0).bit_length() - 1 # 2-adic valuation of d0
                    if d1 % (1 << val): continue      # a*d0 = d1 needs 2^val | d1
                    if val > 24: continue             # 2^val lifts to check; degenerate beyond this
                    u = d0 >> val; Mv = M >> val
                    aBase = ((d1 >> val) * pow(u, -1, Mv)) % Mv
                    for lift in range(1 << val):      # every a == aBase (mod 2^(k-val))
                        a = aBase + lift * Mv
                        c = (seq[1] - a*seq[0]) % M
                        if all((a*seq[i] + c) % M == seq[i+1] for i in range(len(seq)-1)):
                            hits += 1
                            print(f"  HIT {nm} w={wsize} {order} align={al} {direction}: a=0x{a:x} c=0x{c:x}")
print(f"  {'no' if not hits else hits} full-state LCG fits across all word sizes / alignments / orders")
# also: constant-difference (a=1) and pure multiplicative handled above; add x_{i+1} = a*x_i (c=0) check
print("  (even differences handled by 2-adic lifting, so c=0 multiplicative generators such as RANDU and 69069 are covered)")

# ---------- 3. Ciphers in counter/OFB mode under canonical keys ----------
print("\n=== 3. DES / 3DES / RC4 under canonical or tiny keys ===")
try:
    from Crypto.Cipher import DES, DES3, ARC4
    have = True
except ImportError:
    have = False
    print("  pycryptodome not available; installing...")
import subprocess, sys
if not have:
    raise SystemExit("pip install pycryptodome")
targets = {"T166": T166.to_bytes(21,'big'), "B": B.to_bytes(19,'big'),
           "x(H192)": xH192.to_bytes(24,'big'), "x(H160)": xH160.to_bytes(20,'big')}
core = bytes.fromhex("ce563f89a0ed9414f5aa28ad0d96d6795f9c")
def check(stream, label):
    for tn, tb in targets.items():
        if tb in stream or tb[::-1] in stream: print(f"  HIT {label}: contains {tn}")
    if core in stream or core[::-1] in stream: print(f"  HIT {label}: contains 18-byte core")
desKeys = [bytes.fromhex(k) for k in ("0000000000000000","FFFFFFFFFFFFFFFF","0123456789ABCDEF",
    "0101010101010101","FEFEFEFEFEFEFEFE","E0E0E0E0F1F1F1F1","1F1F1F1F0E0E0E0E","133457799BBCDFF1",
    "0E329232EA6D0D73","5555555555555555","AAAAAAAAAAAAAAAA","1234567890ABCDEF","ABCDEF0123456789")]
n3 = 0
for k in desKeys:
    for mode in ("ecb-ctr", "ofb0", "ecb0"):
        try:
            if mode == "ecb-ctr":
                s = b"".join(DES.new(k, DES.MODE_ECB).encrypt(i.to_bytes(8,'big')) for i in range(8))
            elif mode == "ofb0":
                c = DES.new(k, DES.MODE_OFB, iv=bytes(8)); s = c.encrypt(bytes(64))
            else:
                s = DES.new(k, DES.MODE_ECB).encrypt(bytes(64))
            check(s, f"DES/{k.hex()}/{mode}"); n3 += 1
        except ValueError: pass
    for mode in ("ecb-ctr", "ofb0"):
        try:
            k3 = k + bytes(b ^ 0x5A for b in k) + bytes(b ^ 0xA5 for b in k)
            if mode == "ecb-ctr":
                s = b"".join(DES3.new(k3, DES3.MODE_ECB).encrypt(i.to_bytes(8,'big')) for i in range(8))
            else:
                s = DES3.new(k3, DES3.MODE_OFB, iv=bytes(8)).encrypt(bytes(64))
            check(s, f"3DES/{k.hex()}/{mode}"); n3 += 1
        except ValueError: pass
for klen in (1, 2, 3):
    for ki in range(256**klen):
        s = ARC4.new(ki.to_bytes(klen,'big')).encrypt(bytes(96))
        check(s, f"RC4/key={ki:0{2*klen}x}"); n3 += 1
print(f"  {n3} cipher keystreams tested (DES x13 keys x3 modes, 3DES, RC4 all 1-3 byte keys): "
      f"no hits unless printed above")
