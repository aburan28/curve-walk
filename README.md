# curve-walk

Elliptic curve generator multiplication/division walk toolkit and digit-polynomial structural auditor for comparing the SEC 2 prime Koblitz (`k1`) family against the NIST/SECG verifiably-random (`r1`) family.

> **Research code notice:** All field and scalar arithmetic in this repository is variable-time and intended strictly for public-parameter provenance analysis—never for secret-key cryptographic operations.

---

## Background

On all four SEC 2 prime-field Koblitz curves (`secp160k1`, `secp192k1`, `secp224k1`, `secp256k1`), dividing the published generator $G$ by $2$ in the prime-order subgroup ($H = [2^{-1} \bmod q]G$, so $[2]H = G$) yields $x$-coordinates sharing an identical 19-byte (152-bit) interior block $B$:

$$P(z) = D z^{42} + A z^{39} + B z + C, \qquad x(H) = P(16)$$

| Curve | $x(G/2)$ | $D$ | $A$ (12b) | Shared 152-bit block $B$ | $C$ (4b) | $\Phi_9(u)$ rem |
|---|---|---|---|---|---|---:|
| `secp160k1` | `0x48ce563f89a0ed9414f5aa28ad0d96d6795f9c62` | `0x0` | `0x004` | `0x8ce563f89a0ed9414f5aa28ad0d96d6795f9c6` | `0x2` | `0x21` |
| `secp192k1` | `0x554123b78ce563f89a0ed9414f5aa28ad0d96d6795f9c66` | `0x55412` | `0x3b7` | `0x8ce563f89a0ed9414f5aa28ad0d96d6795f9c6` | `0x6` | `0x1b` |
| `secp224k1` | `0x3b78ce563f89a0ed9414f5aa28ad0d96d6795f9c63` | `0x0` | `0x3b7` | `0x8ce563f89a0ed9414f5aa28ad0d96d6795f9c6` | `0x3` | `0x0` |
| `secp256k1` | `0x3b78ce563f89a0ed9414f5aa28ad0d96d6795f9c63` | `0x0` | `0x3b7` | `0x8ce563f89a0ed9414f5aa28ad0d96d6795f9c6` | `0x3` | `0x0` |

`curve-walk` tests whether analogous division-point structure ($H = G/N$, $H = G/(N\cdot b)$, or $H = G/2^N$) exists on the matched-size `r1` curves (`secp160r1`, `secp192r1`, `secp224r1`, `secp256r1`, `secp384r1`, `secp521r1`), including transformations involving each curve's verifiably-random constant $b$.

---

## Separating the Mathematical Claims

`walk.py` evaluates five distinct properties independently—establishing the first two (or hitting 16-bit $(A, C)$ framing) does **not** establish a common polynomial construction:

1. **Curve validity**: $p > 3$ is prime, $4a^3 + 27b^2 \not\equiv 0 \pmod p$, and $H = (x_H, y_H)$ is a finite point on $E: y^2 = x^3 + ax + b \pmod p$.
2. **Group & division validity**: $H \in \langle G \rangle$ ($[q]H = \mathcal{O}$), $\gcd(n, q) = 1$, and $[n]H = G$ **including the exact $y$-coordinate sign**.
3. **Digit-polynomial validity ($P(16)$)**: Separates 16-bit framing $(A=\text{0x3b7}, C=\text{0x3})$ from the 152-bit shared block $B$ and from post-hoc CRT integers:
   - $S_{\text{old}}$ (`S` in `k1.json`): CRT lift across $(p_{160k1}, p_{192k1}, p_{224k1}, p_{256k1}, 16^{42})$ pinned to $S_0 = \text{0x3b78ce563f89a0ed9414f5aa28ad0d96d6795f9c63} \pmod{16^{42}}$.
   - $S_{\text{new}} = S_{\text{old}} + 2 \prod p_{k1}$ (`S_new` in `r1.json`): preserves all four `k1` half-point projections while lifting to a valid curve point (`QR = True`) on all six `r1` curves, at the cost of altering $P(16)$'s low-168-bit coefficients ($A = \text{0x857}, C = \text{0x1}$).
4. **Binary cyclotomic remainder**: Computes $x(u) \bmod \Phi_9(u)$ where $\Phi_9(u) = u^6 + u^3 + 1 \in \mathbb{F}_2[u]$ as an observational field.
5. **Cross-curve common-construction audit**: Checks whether matched curves share a common 152-bit block $B$ at a uniform divisor (as `k1` does at $n=2$) rather than requiring individually fitted divisors $N_i$ with independent $B_i$.

---

## Empirical Findings on `r1` Curves

### 1. Distinct Prime Fields ($p_{k1} \neq p_{r1}$)
None of the matched-size `k1` and `r1` curves share the same prime field $\mathbb{F}_p$ (note `secp160k1` shares its prime with `secp160r2`, not `secp160r1`, and $p_{192r1} \equiv 2 \pmod 3$ would render $y^2 = x^3 + b$ supersingular). Furthermore, $x(G_{192k1}/2)$ and $x(G_{224k1}/2) = S_0$ are quadratic non-residues on `secp192r1` and `secp224r1`, so no scalar multiple or division of $G_{r1}$ can ever produce those $x$-coordinates.

### 2. First Framing Matches $(A = \text{0x3b7}, C = \text{0x3})$
Hitting the 16-bit $(A, C)$ framing occurs at the expected $\sim 2^{16} = 65{,}536$ random-hit rate, with independent, unshared 152-bit $B$ blocks on every curve:

| Curve | Sequential division $G/N$ | Power-of-two division $G/2^N$ | Shared 152-bit $B$? |
|---|---:|---:|---|
| `secp160r1` | Impossible in $[0, p)$ ($p < 2^{160}$; matches `160k1`'s $(A=\text{0x4}, C=\text{0x2})$ at $N=172$) | Impossible in $[0, p)$ | No |
| `secp192r1` | $N = 51{,}697$ (matches `192k1`'s $(A=\text{0x3b7}, C=\text{0x6})$ at $N = 60{,}833$) | $2^{258778}$ | No |
| `secp224r1` | $N = 42{,}453$ | $2^{69967}$ | No |
| `secp256r1` | $N = 107{,}393$ | $2^{9851}$ | No |
| `secp384r1` | $N = 41{,}262$ | $2^{14857}$ | No |
| `secp521r1` | $N = 41{,}931$ | $2^{72217}$ | No |

### 3. 45.32-Billion-Division Dual-Stream C++ Scan (`results/`)
Using the multi-threaded native scanner (`cpp/r1_div_scan.cpp`), we scanned **$N = 1 \dots 5{,}664{,}402{,}432$** simultaneously across both $H = G/N$ and $H = G/(N\cdot b)$ on `secp160r1`, `secp192r1`, `secp224r1`, and `secp256r1` (**45,315,219,456** verified point divisions over 22.6 hours):

- **0 exact matches** against $S_{\text{new}} \bmod p$, $S_0 \bmod p$, $x(G_{k1}/2)$, $B_{k1}$, $B_{S_{\text{new}}}$, or any of 14 modular/integer division-by-$b$ target $B$ constants ($(S_{\text{new}}\cdot b^{-1})\bmod p$, $(S_0\cdot b^{-1})\bmod p$, $(B_{k1}\cdot b^{-1})\bmod p$, $S_{\text{new}} \mathbin{//} b$, $(S_{\text{new}} \mathbin{//} b)\bmod p$, $S_{\text{old}} \mathbin{//} b$, $(S_{\text{old}} \mathbin{//} b)\bmod p$).
- **0 exact matches or cross-curve 152-bit $B$ collisions** across 8,388,608 indexed framing invariants for both raw $x(H)$ and field-divided $(x(H)\cdot b^{-1})\bmod p$.
- **0 hits** with $D = 0$ ($x < 2^{168}$) on `secp192r1`, `secp224r1`, or `secp256r1` (best minimum-$D$ records reached 17 leading zero bits across all three curves, matching uniform random expectation for $\sim 5.66\times 10^9 \approx 2^{32.4}$ trials with 16-bit $(A,C)$ filtering: $32.4 + 1 - 16 \approx 17.4$ bits).

Full telemetry and record events are archived in [`results/r1_dual_stream_5.66B_status.json`](results/r1_dual_stream_5.66B_status.json) and [`results/r1_dual_stream_5.66B_events.jsonl`](results/r1_dual_stream_5.66B_events.jsonl).

---

## Usage

### Python CLI (`walk.py` — zero external dependencies, Python 3.9+)

```bash
# 1. Verify the four SEC 2 k1 half-point projections from k1.json
python3 walk.py k1.json

# 2. Audit k1 shared-B common construction and CRT distinction
python3 walk.py k1.json --mode requirements --direction div --criterion shared_b --limit 4 --audit-family

# 3. Sequential integer division G, G/2, G/3, ... on r1 curves until (A=0x3b7, C=0x3)
python3 walk.py r1.json --mode requirements --direction div --step-mode divisor --criterion framing --limit 110000 --audit-family

# 4. Fast batched power-of-two division G / 2^N across r1 curves up to 300,000 halvings
python3 walk.py r1.json --mode requirements --direction div --step-mode power --criterion framing --limit 300000 --audit-family

# 5. Run the unit test suite
python3 -m unittest -v
```

### Native Multi-Threaded C++17 Scanner (`cpp/r1_div_scan.cpp`)

Requires a C++17 compiler with 128-bit integer support (`clang++` or `g++` on 64-bit ARM64 / x86_64):

```bash
# Build and run startup self-tests + unit tests
make test

# Launch a multi-core dual-stream (G/N and G/(N*b)) scan with live JSON checkpoints
./cpp/r1_div_scan --out-dir . --threads 16
```

At startup, `r1_div_scan` verifies 13 exact 256-bit point-division and modular-division test vectors against OpenSSL/Python before scanning, and writes periodic progress to `r1_status.json` and record/match events to `r1_events.jsonl`.

---

## License

Released under the [MIT License](LICENSE).
