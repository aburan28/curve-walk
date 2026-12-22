import os
import sys, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ec import *
D = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data.json")))
T166 = int(D["T166"],16); xH192 = int(D["k1"]["192"]["Hx"],16); xH160 = int(D["k1"]["160"]["Hx"],16)
p160 = 2**160-2**32-21389
carriers = {
 "secp160r2": (p160, -3, 0xB4E134D3FB59EB8BAB57274904664D5AF50388BA,
   0x0100000000000000000000351EE786A818F3A1A16B,
   (0x52DCB034293A117E1F4FF11B30F7199D3144CE6D, 0xFEAFFEF2E331F296E071FA0DF9982CFEA7D43F2E)),
 "secp160k1": (p160, 0, 7, 0x0100000000000000000001B8FA16DFAB9ACA16B6B3,
   (int(D["k1"]["160"]["Gx"],16), int(D["k1"]["160"]["Gy"],16))),
}
MASK = (1<<160)-1
windows = {
 "T166 low 160":        T166 & MASK,
 "T166 high 160":       T166 >> 6,
 "T166 mod p160":       T166 % p160,
 "x(H192) low 160":     xH192 & MASK,
 "x(H192)[8:168]":      (xH192 >> 8) & MASK,
 "x(H192)[16:176]":     (xH192 >> 16) & MASK,
 "x(H192) high 160":    xH192 >> (xH192.bit_length()-160),
 "x(H160)":             xH160,
 "B<<4 (block in place)": (int(D["B"],16) << 4) & MASK,
 "B<<8":                (int(D["B"],16) << 8) & MASK,
}
BABY = 1 << 20; GIANT = 1 << 14      # range 2^34
for cn, (p, a, b, n, G) in carriers.items():
    E = Curve(cn, p, a % p, b, n)
    t0 = time.time()
    tab = {}; cur = None
    for j in range(BABY):
        tab[cur[0] if cur else -1] = j
        cur = E.add(cur, G)
    BG = E.mul(BABY, G); negBG = (BG[0], (-BG[1]) % p)
    print(f"{cn}: baby table built ({time.time()-t0:.0f}s)")
    for wn, x in windows.items():
        if x >= p: continue
        R = E.liftEven(x)
        if R is None:
            print(f"  {wn:24s} does not lift"); continue
        hit = None
        for Rs in (R, (R[0], (-R[1]) % p)):
            cur = Rs
            for i in range(GIANT+1):
                key = cur[0] if cur else -1
                if key in tab:
                    for cand in (i*BABY + tab[key], i*BABY - tab[key]):
                        if cand > 0 and E.mul(cand, G) == Rs: hit = cand; break
                    if hit: break
                cur = E.add(cur, negBG)
            if hit: break
        print(f"  {wn:24s} lifts; k<2^34 with [k]G = R: {hit if hit else 'none'}")
    print(f"  ({time.time()-t0:.0f}s)")
