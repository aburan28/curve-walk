import os
# Hypothesis 4: Kaliski/Dual_EC-style generator over a 160-bit curve, output = x([s]Q) truncated by 8 bits.
# B (152 bits) would be a truncated output; the 256 completions of B are candidate x-coordinates.
# Recoverable fingerprint: small initial state s (the lazy-seed case). BSGS s < 2^34, both signs, each completion.
import sys, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ec import *
D = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data.json")))
B = int(D["B"],16); p160 = 2**160-2**32-21389
carriers = {
 "secp160r1": (2**160-2**31-1, -3, 0x1C97BEFC54BD7A8B65ACF89F81D4D4ADC565FA45,
   0x0100000000000000000001F4C8F927AED3CA752257,
   (0x4A96B5688EF573284664698968C38BB913CBFC82, 0x23A628553168947D59DCC912042351377AC5FB32)),
 "secp160r2": (p160, -3, 0xB4E134D3FB59EB8BAB57274904664D5AF50388BA,
   0x0100000000000000000000351EE786A818F3A1A16B,
   (0x52DCB034293A117E1F4FF11B30F7199D3144CE6D, 0xFEAFFEF2E331F296E071FA0DF9982CFEA7D43F2E)),
 "secp160k1": (p160, 0, 7, 0x0100000000000000000001B8FA16DFAB9ACA16B6B3,
   (int(D["k1"]["160"]["Gx"],16), int(D["k1"]["160"]["Gy"],16))),
}
BABY = 1 << 20; GIANT = 1 << 14
for cn, (p, a, b, n, G) in carriers.items():
    E = Curve(cn, p, a % p, b, n); t0 = time.time()
    tab = {}; cur = None
    for j in range(BABY):
        tab[cur[0] if cur else -1] = j; cur = E.add(cur, G)
    BG = E.mul(BABY, G); negBG = (BG[0], (-BG[1]) % p)
    print(f"{cn}: baby table ({time.time()-t0:.0f}s)", flush=True)
    lifted = 0; hits = []
    for name, cands in (("B<<8|t (low byte dropped)", [(B << 8) | t for t in range(256)]),
                        ("t<<152|B (high byte dropped)", [(t << 152) | B for t in range(256)])):
        for x in cands:
            if x >= p: continue
            R = E.liftEven(x)
            if R is None: continue
            lifted += 1
            for Rs in (R, (R[0], (-R[1]) % p)):
                cur = Rs
                for i in range(GIANT+1):
                    key = cur[0] if cur else -1
                    if key in tab:
                        for cand in (i*BABY + tab[key], i*BABY - tab[key]):
                            if cand > 0 and E.mul(cand, G) == Rs: hits.append((name, x, cand))
                    cur = E.add(cur, negBG)
        print(f"  {name}: done, lifted so far {lifted}", flush=True)
    print(f"  {cn}: {lifted} of 512 completions lift; s<2^34 hits: {hits if hits else 'none'}  ({time.time()-t0:.0f}s)", flush=True)
