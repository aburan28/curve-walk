import os
import json, math
S = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "scan.json")))
print("=== BADA55-style manipulation capacity: how many curves could the designer")
print("    have chosen among while still looking like 'first hit under a natural rule'? ===\n")
pub = {160: 21389, 192: 4553, 224: 6803, 256: 977}
for w in (160, 192, 224, 256):
    rows = [r for r in S[str(w)] if r["c"] <= pub[w] and r["primeOrderBs"]]
    k = len(rows)
    print(f"  secp{w}k1: {k} candidate prime-order curve(s) up to the published c "
          f"-> log2 = {math.log2(k):.2f} bits of choice in p")
print()
print("  b within a curve: all b in the prime-order sextic class give isomorphic curves")
print("  -> 0 bits.  Total freedom in (p, b) across all four curves: ~2.3 bits, all at 160.")
print()
print("  A hidden vulnerability V exploitable through this freedom would have to hold for")
print("  >= 1 in 5 of random j=0 curves. secp256k1 is the most scrutinised curve in existence.")
print("  => The field/curve choice cannot carry a kleptographic payload. Only G can.")
print()
print("=== Freedom in the base point ===")
print("  G is any of ~2^w points: w bits per curve, 832 bits total. Unconstrained.")
print("  But a base point confers no DLP advantage (all generators are equivalent under Aut).")
print("  So a kleptographic G is a COVERT CHANNEL, not a weak parameter. The question becomes:")
print("  what does the 166-bit shared value encode, and under what key?")
