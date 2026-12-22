# Base-point provenance and kleptographic-channel analysis of the SEC 2 k1 curves

Independent analysis prompted by *A Unified 1,024-Bit Generative Model for the SEC 2 Prime-Field
Koblitz Curves* (v0.3) and this repository. Every script here is self-contained
(`python3 -I scripts/<name>.py` from this directory; `gcc -O3 -march=native` for the C), reads
only `data.json` / `scan.json`, and prints the result it is cited for. Raw outputs are in
`results/`.

## Question

The paper's central observation is that a 152-bit block
`B = 0x8ce563f89a0ed9414f5aa28ad0d96d6795f9c6` appears at bit offset 4 in the half-point
x-coordinate `x([(n+1)/2] G)` of all four k1 curves, and that `x(H224) = x(H256) = T166`.
We take the paper's working assumption at face value — *suppose this is a planted,
kleptographic artefact* — and ask what mechanism could have produced it that is
**recoverable from public data**. A backdoor nobody can recover from public data is,
to every observer but its author, indistinguishable from a watermark.

## Mechanism-independent bounds

These hold whatever the attack is.

1. **Capacity** (`capacity.py`). The only free choices in the SEC 2 k1 generation are the
   prime (first `c` making `2^w - 2^32 - c` prime with a prime-order `y^2 = x^3 + b`) and `b`.
   Counting candidate primes skipped before the published one gives log2(5) ≈ 2.3 bits of
   designer choice at 160 and 0 bits at 192/224/256. `b` carries 0 bits: `E_b ≅ E_{b·u^6}`,
   so every `b` in a sextic-twist class is the same curve.
2. **Generator equivalence.** The discrete-log problem is random-self-reducible across
   generators: an algorithm solving DLP to base `G` solves it to any base `G'` via
   `log_{G'} Q = A(Q) · A(G')^{-1}`. So no choice of `G` (or `H = G/2`) can weaken the group;
   anything planted in the base point is a **channel**, not a key-recovery lever.
   (One caveat: the isomorphism in (1) rescales `x`, so the published *coordinate chart* is
   a `b`-dependent choice even though the curve is not.)
3. **Payload width.** The block is 152 bits; `T166` is 166 bits. That is one 160-bit
   carrier-curve x-coordinate — enough for a complete Young–Yung EC SETUP whose secret is
   derived from `[k] Y_A`, or for raw generator state. It is not enough for two field elements.
   This bounds the *shape* of a channel; it does not exclude one.

## Recoverability tests (all negative)

| Hypothesis | Fingerprint if true | Test | Result |
|---|---|---|---|
| GF(2)-linear generator (LFSR) — motivated by the paper's `GF(2)[u]` factorisation of `T166` | linear complexity `L ≪ n/2` | Berlekamp–Massey, both bit orders, plus complexity profile (`lfsr2.py`, `ideate1.py` §1) | `L = 84/166, 76/152, 94/187, 80/160` — all within 1 of `n/2`; max jump ≤ 7, longest plateau ≤ 9 bits |
| GF(2^8)-linear (byte LFSR) | low byte-complexity | BM over GF(256), polys 0x11b/0x11d, both orders | `L = n/2` in every case |
| Full-state LCG with **arbitrary** `(a, c)` | 3 words determine `(a, c)`, rest verify | algebraic recovery with 2-adic lifting for even differences (covers `c = 0` generators such as RANDU), 16/24/32-bit words, both endian, all alignments, both directions (`ideate1.py` §2) | no fit |
| Truncated-output LCGs with named constants (MSVC, ANSI C, Borland, BSD, NR, Park–Miller, Wichmann–Hill; glibc TYPE_3 partial) | seed brute force reproduces 18-byte core | `prngsearch.c` (`results/chain*.out`, `chainB.err` for the glibc progress log) | none (glibc 56 % of 2^32 seeds covered) |
| 48-bit LCGs (java.util.Random, lrand48) | exact state inversion from one output word | `lcg48.py`, full 2^48 state space, both byte orders, 4 alignments (self-test: recovers a planted seed) | none |
| FIPS 186 Appendix 3.1 SHA-1 generator | small or canonical `XKEY` | `fips186.py`: `XKEY < 2^16` plus named constants, `q ∈ {2^160, n_160, n_192, n_224, n_256}` | none |
| 15-bit LCG `>>7` byte idiom | inversion | `hibyte.c` | none |
| MT19937-1998 | seed brute force | `prngsearch.c` | none (MT19937-2002 seeding post-dates SEC 2 v1.0) |
| DES / 3DES counter & OFB, 13 canonical keys; RC4 all 1–3 byte keys | keystream contains block | `ideate1.py` §3 (16.8 M keystreams; needs `pycryptodome`) | none |
| `G` or `H` = `[t] P0` from the smallest-x point | small `t` | `channels.py`, `t < 2^32`, all four curves | none |
| r1 SHA-1 seeds vs. k1 coordinates | window match or hash match | `channels.py` | none |
| Young–Yung kleptogram carrier: embedded value = `x([k] G_A)` on a 1999-era 160-bit curve | small ephemeral `k` | BSGS `k < 2^34`, both signs, every natural lifting window of `T166`/`x(H192)`/`x(H160)` on secp160r1 (37 windows), secp160r2, secp160k1 (`carrier.py`, `carrier2.py`) | none; note `x(H160)` itself contains `B`, so secp160k1 cannot be the carrier |
| Dual_EC-style EC generator: `B` = `x([s] Q)` truncated by one byte (the 8-bit truncation is fitted to `|B| = 152`; Dual_EC's own convention would be 16 bits) | small initial state `s` | BSGS `s < 2^34` over all 512 one-byte completions of `B` on secp160r1/r2/k1 (`kaliski.py`) | **PENDING** (long-running; `results/kaliski.out`) |

## Reading

* The `GF(2)[u]` factorisation `(u+1)^4 · Φ9 · …` of `T166` is what a random degree-166
  polynomial looks like (expected ≈ ln 166 ≈ 5 irreducible factors; `P[(u+1)^4 | f] = 2^-4`,
  `P[Φ9 | f] = 2^-6`, jointly `2^-10` — against a look-elsewhere budget of ≥ 8 coordinates ×
  2 bit orders × several named small factors). Linear complexity at `n/2` excludes every
  `GF(2)`-linear recurrence of length ≤ `n/2` (uniqueness holds when `2L ≤ n`). It does **not**
  exclude LFSRs behind a nonlinear combiner, filter or clock control, which have near-maximal
  linear complexity by design.
* Taken together with the bounds, a planted mechanism has two places left to live:
  (a) a weakness of the `j = 0` class itself, which involves no hidden parameter and for which
  the shared block is irrelevant; or (b) a base-point channel whose decoder is not in the public
  data. Every *lazily instantiated* form of (b) — small seed, small ephemeral scalar, weak
  generator — has been tested and is absent. A competently instantiated channel (random 160-bit
  `k`, secret `y_A`) leaves no fingerprint in public data by construction, and nothing here
  bears on it.
* The identical block in four curves means identical generator *state*, i.e. a copied
  constant; every mechanism above predicts that equally, so the sharing itself does not
  discriminate between them.

## Running

```
pip install pycryptodome                       # ideate1.py only
python3 -I scripts/lfsr2.py                    # seconds
python3 -I scripts/capacity.py                 # seconds
python3 -I scripts/lcg48.py                    # seconds
python3 -I scripts/ideate1.py                  # ~5 min
python3 -I scripts/fips186.py                  # ~3 min
python3 -I scripts/channels.py                 # ~10 min
python3 -I scripts/carrier2.py                 # ~1 h
python3 -I scripts/kaliski.py                  # hours
gcc -O3 -march=native scripts/prngsearch.c -o prngsearch && ./prngsearch msvc   # modes: see usage
gcc -O3 -march=native scripts/hibyte.c -o hibyte && ./hibyte
```

## Not covered

* glibc `random()` TYPE_3 beyond 56 % of the 2^32 seed space; MT19937-2002 (seeding post-dates SEC 2 v1.0).
* Truncated-output LCGs with *unknown* constants (needs the Frieze–Håstad–Kannan–Lagarias–Shamir lattice attack).
* 16-bit packing idioms for 15-bit LCGs other than `>>7`; byte-masked `lrand48` output.
* ANSI X9.17 / X9.31 (3DES with timestamp) — canonical-key 3DES-OFB above is not X9.17.
* LFSRs with nonlinear combiners/filters/clocking (would need quadratic span or 2-adic complexity).
* 16-bit-truncation (144-bit window) variant of the EC-generator test.
* Carrier curves other than the three 160-bit SEC 2 curves.
