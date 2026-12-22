import os
import sys, hashlib, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ec import *
D = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data.json")))

k1 = {}
for w in ("160","192","224","256"):
    k = D["k1"][w]
    k1[int(w)] = dict(p=int(k["p"],16), b=k["b"], n=int(k["n"],16),
        Gx=int(k["Gx"],16), Gy=int(k["Gy"],16), Hx=int(k["Hx"],16), Hy=int(k["Hy"],16))
seeds = {nm: int(v["seed"],16) for nm, v in D["r1"].items()}

print("=== Test: are the r1/r2 SHA-1 seeds derived from k1 coordinates? ===")
coords = {f"secp{w}k1.{nm}": v for w, k in k1.items() for nm, v in k.items() if nm in ("Gx","Gy","Hx","Hy")}
hits = []
# (a) seed as a 160-bit window of any coordinate
for cn, cv in coords.items():
    for off in range(max(1, cv.bit_length()-159)):
        win = (cv >> off) & ((1<<160)-1)
        for sn, sv in seeds.items():
            if win == sv: hits.append(("window", cn, off, sn))
# (b) seed == H(coordinate) under SHA-1/MD5/RIPEMD-160, several encodings
for cn, cv in coords.items():
    w = int(cn[4:7])
    for enc, data in (("be", cv.to_bytes(w//8,'big')), ("min", cv.to_bytes((cv.bit_length()+7)//8,'big')),
                      ("hex", f"{cv:x}".encode()), ("HEX", f"{cv:X}".encode()), ("dec", str(cv).encode())):
        for algo in ("sha1","md5","ripemd160"):
            h = int.from_bytes(hashlib.new(algo, data).digest(), 'big')
            for sn, sv in seeds.items():
                if h == sv: hits.append(("hash", algo, cn, enc, sn))
# (c) coordinate window == H(seed)
for sn, sv in seeds.items():
    for algo in ("sha1","md5","ripemd160"):
        h = int.from_bytes(hashlib.new(algo, sv.to_bytes(20,'big')).digest(), 'big')
        for cn, cv in coords.items():
            for off in range(max(1, cv.bit_length()-159)):
                if ((cv >> off) & ((1<<160)-1)) == h: hits.append(("rev", algo, sn, cn, off))
print(f"  {len(coords)} coordinates x {len(seeds)} seeds, 3 hashes, 5 encodings, all windows")
print(f"  hits: {hits if hits else 'NONE'}")

print("\n=== Test: is G or H a small multiple of the canonical smallest-x point? ===")
M = 1 << 16    # BSGS range 2^32
for w, k in k1.items():
    E = Curve("", k["p"], 0, k["b"], k["n"])
    x = 1
    while True:
        P0 = E.liftEven(x)
        if P0 is not None and P0[1] != 0: break
        x += 1
    t0 = time.time()
    tab = {}; cur = None
    for j in range(M):
        tab[cur[0] if cur else -1] = j
        cur = E.add(cur, P0)
    negMP = E.mul(M, P0); negMP = (negMP[0], (-negMP[1]) % k["p"])
    res = {}
    for label, tgt in (("G", (k["Gx"], k["Gy"])), ("H", (k["Hx"], k["Hy"]))):
        cur = tgt; found = None
        for i in range(M+1):
            key = cur[0] if cur else -1
            if key in tab:
                for cand in (i*M + tab[key], i*M - tab[key]):
                    if cand > 0 and E.mul(cand, P0) == tgt: found = cand; break
                if found: break
            cur = E.add(cur, negMP)
        res[label] = found
    print(f"  secp{w}k1: P0 = smallest-x point (x={x});  "
          f"G = [t]P0 for t<2^32: {res['G'] if res['G'] else 'no'};  "
          f"H = [t]P0: {res['H'] if res['H'] else 'no'}   ({time.time()-t0:.0f}s)")
