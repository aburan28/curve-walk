import os
# Given a PRNG name and seed, regenerate 4096 bytes and report everything from the SEC 2
# corpus that appears in the stream. Run only on a HIT line from prngsearch.
import sys, json
D = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data.json")))
prng, seed, order = sys.argv[1], int(sys.argv[2]), sys.argv[3]

def lcg15(a, c, s, n):
    out = []
    for _ in range(n):
        s = (a*s + c) & 0xffffffff; out.append(((s >> 16) & 0x7fff) & 0xff)
    return bytes(out)
def nr32(s, n):
    b = bytearray()
    for _ in range(n//4):
        s = (1664525*s + 1013904223) & 0xffffffff; b += s.to_bytes(4, 'big')
    return bytes(b)
def pm(s, n):
    b = bytearray()
    for _ in range(n//4):
        s = (16807*s) % 2147483647; b += s.to_bytes(4, 'big')
    return bytes(b)
def mt1998(s, n):
    N, M = 624, 397
    mt = [0]*N; mt[0] = s & 0xffffffff
    for i in range(1, N): mt[i] = (69069*mt[i-1]) & 0xffffffff
    def temper(y):
        y ^= y >> 11; y ^= (y << 7) & 0x9d2c5680; y ^= (y << 15) & 0xefc60000; y ^= y >> 18
        return y & 0xffffffff
    b = bytearray(); idx = N
    while len(b) < n:
        if idx >= N:
            for k in range(N):
                y = (mt[k] & 0x80000000) | (mt[(k+1) % N] & 0x7fffffff)
                mt[k] = mt[(k+M) % N] ^ (y >> 1) ^ (0x9908b0df if y & 1 else 0)
            idx = 0
        b += temper(mt[idx]).to_bytes(4, 'big'); idx += 1
    return bytes(b)
gens = {"MSVC": lambda s,n: lcg15(214013, 2531011, s, n),
        "ANSI-C": lambda s,n: lcg15(1103515245, 12345, s, n),
        "Borland": lambda s,n: lcg15(22695477, 1, s, n),
        "NR32": nr32, "ParkMiller": pm, "MT19937-1998": mt1998}
key = next(k for k in gens if prng.startswith(k))
stream = gens[key](seed, 4096)
if "LE" in prng:   # re-pack words little-endian
    stream = b"".join(stream[i:i+4][::-1] for i in range(0, len(stream), 4))
if order == "reversed": stream = stream[::-1]

def find(label, val, nbytes):
    bs = val.to_bytes(nbytes, 'big')
    for name, s in (("stream", stream),):
        i = s.find(bs)
        if i >= 0: print(f"  FOUND {label} at byte {i}")
        j = s.find(bs[::-1])
        if j >= 0: print(f"  FOUND {label} (byte-reversed) at byte {j}")
print(f"regenerated {len(stream)} bytes from {prng} seed={seed}")
find("T166 (21B)", int(D["T166"],16), 21)
find("x(H192) 24B", int(D["k1"]["192"]["Hx"],16), 24)
find("x(H160) 20B", int(D["k1"]["160"]["Hx"],16), 20)
find("0x55412 (3B)", 0x55412, 3)
for w in ("160","192","224","256"):
    find(f"x(G{w})", int(D["k1"][w]["Gx"],16), int(w)//8)
for nm, v in D["r1"].items():
    find(f"seed {nm}", int(v["seed"],16), 20)
