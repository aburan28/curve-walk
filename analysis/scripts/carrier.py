import os
import sys, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ec import *
D = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data.json")))
T166 = int(D["T166"],16); xH192 = int(D["k1"]["192"]["Hx"],16); xH160 = int(D["k1"]["160"]["Hx"],16)

# candidate 160-bit carrier curves available in 1999-2000
carriers = {
 "secp160r1": (2**160-2**31-1, -3, 0x1C97BEFC54BD7A8B65ACF89F81D4D4ADC565FA45,
   0x0100000000000000000001F4C8F927AED3CA752257,
   (0x4A96B5688EF573284664698968C38BB913CBFC82, 0x23A628553168947D59DCC912042351377AC5FB32)),
 "secp160r2": (2**160-2**32-21389, -3, 0xB4E134D3FB59EB8BAB57274904664D5AF50388BA,
   0x0100000000000000000000351EE786A818F3A1A16B,
   (0x52DCB034293A117E1F4FF11B30F7199D3144CE6D, 0xFEAFFEF2E331F296E071FA0DF9982CFEA7D43F2E)),
 "secp160k1": (2**160-2**32-21389, 0, 7,
   0x0100000000000000000001B8FA16DFAB9ACA16B6B3,
   (int(D["k1"]["160"]["Gx"],16), int(D["k1"]["160"]["Gy"],16))),
}
# every 160-bit window of the shared material that could be x(R)
windows = {}
for nm, v in (("T166", T166), ("x(H192)", xH192)):
    for off in range(v.bit_length() - 159):
        windows[f"{nm}[{off}:{off+160}]"] = (v >> off) & ((1<<160)-1)
windows["x(H160) itself"] = xH160
windows["T166 mod p160"] = T166 % (2**160-2**32-21389)

print("=== Kleptogram test: is the embedded value x([k]G_A) on a 160-bit carrier? ===")
print("    Step 1 — which windows even lift to a point on which carrier (chance = 1/2 each)")
lifts = {}
for cn, (p, a, b, n, G) in carriers.items():
    E = Curve(cn, p, a % p, b, n)
    for wn, x in windows.items():
        if x >= p: continue
        pt = E.liftEven(x)
        if pt is not None:
            lifts.setdefault(cn, []).append((wn, pt))
    print(f"  {cn}: {len(lifts.get(cn, []))} of {sum(1 for x in windows.values() if x < p)} windows lift")

print("\n    Step 2 — for every lifting window, BSGS for a SMALL ephemeral k with [k]G_A = R, k < 2^34")
print("    (a small k is the classic implementation flaw that makes a kleptogram recoverable)")
M = 1 << 17
for cn, (p, a, b, n, G) in carriers.items():
    if cn not in lifts: continue
    E = Curve(cn, p, a % p, b, n)
    t0 = time.time()
    tab = {}; cur = None
    for j in range(M):
        tab[cur[0] if cur else -1] = j
        cur = E.add(cur, G)
    MG = E.mul(M, G); negMG = (MG[0], (-MG[1]) % p)
    for wn, R in lifts[cn]:
        # R and -R both: a kleptogram would embed x only
        for Rsign in (R, (R[0], (-R[1]) % p)):
            cur = Rsign; found = None
            for i in range(M+1):
                key = cur[0] if cur else -1
                if key in tab:
                    for cand in (i*M + tab[key], i*M - tab[key]):
                        if cand > 0 and E.mul(cand, G) == Rsign: found = cand; break
                    if found: break
                cur = E.add(cur, negMG)
            if found:
                print(f"  *** {cn}: {wn} = [{found}] G_A  <-- SMALL EPHEMERAL k FOUND")
                break
        else:
            continue
        break
    else:
        print(f"  {cn}: no window is a multiple k < 2^34 of G_A   ({time.time()-t0:.0f}s)")

print("\n    Step 3 — would the carrier's OWN base point be consistent with being the kleptogram's")
print("    first (un-embedded) output?  x(H160) contains the same block B as the others:")
print(f"    B in x(H160): {((xH160 >> 4) & ((1<<152)-1)) == int(D['B'],16)}")
print("    => if secp160k1 were the carrier, its own half-point would be independent of B. It isn't.")
print("       A pre-existing carrier (secp160r1) is the only chronologically coherent option.")
