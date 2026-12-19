"""Check public generator projections and division-point polynomial requirements
on y² = x³ + ax + b over a prime field.

Variable-time research code.
S source: https://rickmark.me/blog/wip-p256-half-point-polynomial/#k1-projections
Curve parameters in k1.json and r1.json from OpenSSL ecparam.
"""
import argparse
import json
from math import gcd
from pathlib import Path

# Original k1 digit-polynomial P(z) = D*z^42 + A*z^39 + B*z + C at z = 16
ORIG_A = 0x3B7
ORIG_B = 0x8CE563F89A0ED9414F5AA28AD0D96D6795F9C6
ORIG_C = 0x3
S0 = (ORIG_A << 156) | (ORIG_B << 4) | ORIG_C

# Binary cyclotomic polynomial Phi_9(u) = u^6 + u^3 + 1 over GF(2)[u]
PHI9_POLY = 0b1001001

_MR_BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)


def is_probable_prime(n):
    """Deterministic Miller-Rabin for 64-bit integers; 12-base strong test above."""
    if n < 2:
        return False
    for small in _MR_BASES:
        if n == small:
            return True
        if n % small == 0:
            return False
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in _MR_BASES:
        if a >= n:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def decompose_poly(x):
    """Decompose x >= 0 into P(16) = D*16^42 + A*16^39 + B*16 + C."""
    return {
        "D": x >> 168,
        "A": (x >> 156) & 0xFFF,
        "B": (x >> 4) & ((1 << 152) - 1),
        "C": x & 0xF,
    }


def phi9_remainder(x):
    """Remainder of x (as a binary polynomial in GF(2)[u]) modulo u^6 + u^3 + 1."""
    acc = 0
    while x:
        acc ^= x & 0x1FF
        x >>= 9
    for bit in (8, 7, 6):
        if (acc >> bit) & 1:
            acc ^= PHI9_POLY << (bit - 6)
    return acc


def sqrt_mod_p(rhs, p):
    """Return smallest y with y^2 == rhs (mod p), or None if non-residue."""
    rhs %= p
    if rhs == 0:
        return 0
    if pow(rhs, (p - 1) // 2, p) != 1:
        return None
    if p % 4 == 3:
        y = pow(rhs, (p + 1) // 4, p)
    else:
        q, s = p - 1, 0
        while q % 2 == 0:
            q //= 2
            s += 1
        z = 2
        while pow(z, (p - 1) // 2, p) != p - 1:
            z += 1
        m = s
        c = pow(z, q, p)
        t = pow(rhs, q, p)
        r = pow(rhs, (q + 1) // 2, p)
        while t != 1:
            i, tmp = 1, (t * t) % p
            while tmp != 1:
                tmp = (tmp * tmp) % p
                i += 1
            b_ts = pow(c, 1 << (m - i - 1), p)
            b_sq = (b_ts * b_ts) % p
            m, c, t, r = i, b_sq, (t * b_sq) % p, (r * b_ts) % p
        y = r
    return min(y, p - y)


def _make_ec_ops(p, a):
    """Return affine and Jacobian arithmetic closures over E(F_p)."""

    def add(P, Q):
        if P is None or Q is None:
            return Q if P is None else P
        x, y = P
        u, v = Q
        if x == u:
            if (y + v) % p == 0:
                return None
            m = (3 * x * x + a) * pow(2 * y, -1, p) % p
        else:
            m = (v - y) * pow(u - x, -1, p) % p
        r = (m * m - x - u) % p
        return r, (m * (x - r) - y) % p

    def mul(k, P):
        if k < 0:
            P = None if P is None else (P[0], (-P[1]) % p)
            k = -k
        R = None
        for bit in bin(k)[2:]:
            R = add(R, R)
            if bit == "1":
                R = add(R, P)
        return R

    def dbl_jac(X1, Y1, Z1):
        if Z1 == 0 or Y1 == 0:
            return (0, 1, 0)
        Y1_sq = (Y1 * Y1) % p
        S_j = (4 * X1 * Y1_sq) % p
        Z1_sq = (Z1 * Z1) % p
        M_j = (3 * X1 * X1 + a * ((Z1_sq * Z1_sq) % p)) % p
        X3 = (M_j * M_j - 2 * S_j) % p
        Y3 = (M_j * (S_j - X3) - 8 * Y1_sq * Y1_sq) % p
        Z3 = (2 * Y1 * Z1) % p
        return (X3, Y3, Z3)

    def add_jac_aff(X1, Y1, Z1, x2, y2):
        if Z1 == 0:
            return (x2, y2, 1)
        Z1Z1 = (Z1 * Z1) % p
        U2 = (x2 * Z1Z1) % p
        S2 = (y2 * Z1 * Z1Z1) % p
        H = (U2 - X1) % p
        if H == 0:
            if S2 != Y1:
                return (0, 1, 0)
            return dbl_jac(X1, Y1, Z1)
        HH = (H * H) % p
        I = (4 * HH) % p
        J_v = (H * I) % p
        r = (2 * (S2 - Y1)) % p
        V = (X1 * I) % p
        X3 = (r * r - J_v - 2 * V) % p
        Y3 = (r * (V - X3) - 2 * Y1 * J_v) % p
        Z3 = (2 * Z1 * H) % p
        return (X3, Y3, Z3)

    def add_jac(J1, J2):
        X1, Y1, Z1 = J1
        X2, Y2, Z2 = J2
        if Z1 == 0:
            return J2
        if Z2 == 0:
            return J1
        if Z2 == 1:
            return add_jac_aff(X1, Y1, Z1, X2, Y2)
        Z1Z1 = (Z1 * Z1) % p
        Z2Z2 = (Z2 * Z2) % p
        U1 = (X1 * Z2Z2) % p
        U2 = (X2 * Z1Z1) % p
        S1 = (Y1 * Z2 * Z2Z2) % p
        S2 = (Y2 * Z1 * Z1Z1) % p
        if U1 == U2:
            if S1 != S2:
                return (0, 1, 0)
            return dbl_jac(X1, Y1, Z1)
        H = (U2 - U1) % p
        I = (4 * H * H) % p
        J_v = (H * I) % p
        r = (2 * (S2 - S1)) % p
        V = (U1 * I) % p
        X3 = (r * r - J_v - 2 * V) % p
        Y3 = (r * (V - X3) - 2 * S1 * J_v) % p
        Z3 = (((Z1 + Z2) * (Z1 + Z2) - Z1Z1 - Z2Z2) * H) % p
        return (X3, Y3, Z3)

    def mul_small_jac(k, J):
        if k == 2:
            return dbl_jac(*J)
        R = (0, 1, 0)
        Q = J
        while k:
            if k & 1:
                R = add_jac(R, Q)
            k >>= 1
            if k:
                Q = dbl_jac(*Q)
        return R

    def batch_to_affine(jac_list, x_only=False):
        """Convert Jacobian points to affine (or x-only + z_inv) with one inverse."""
        out = [None] * len(jac_list)
        z_invs = [0] * len(jac_list) if x_only else None
        nonzero = []
        prefs = []
        acc = 1
        for idx, (X, Y, Z) in enumerate(jac_list):
            if Z != 0:
                acc = (acc * Z) % p
                nonzero.append(idx)
                prefs.append(acc)
        if not nonzero:
            return (out, z_invs) if x_only else out
        inv_acc = pow(acc, -1, p)
        for pos in range(len(nonzero) - 1, -1, -1):
            idx = nonzero[pos]
            X, Y, Z = jac_list[idx]
            prev = prefs[pos - 1] if pos > 0 else 1
            z_inv = (inv_acc * prev) % p
            inv_acc = (inv_acc * Z) % p
            z2 = (z_inv * z_inv) % p
            if x_only:
                z_invs[idx] = z_inv
                out[idx] = (X * z2) % p
            else:
                out[idx] = ((X * z2) % p, (Y * z2 * z_inv) % p)
        return (out, z_invs) if x_only else out

    def build_radix256_table(P0, max_scalar_bits):
        """Precompute radix-256 affine multiples of P0 for fast arbitrary scalar muls."""
        nbytes = (max_scalar_bits + 7) // 8
        raw_jac = []
        bx, by = P0
        for _ in range(nbytes):
            J = (bx, by, 1)
            raw_jac.append(J)
            for _ in range(2, 256):
                J = add_jac_aff(J[0], J[1], J[2], bx, by)
                raw_jac.append(J)
            J8 = (bx, by, 1)
            for _ in range(8):
                J8 = dbl_jac(*J8)
            aff8 = batch_to_affine([J8])[0]
            if aff8 is None:
                while len(raw_jac) < nbytes * 255:
                    raw_jac.append((0, 1, 0))
                break
            bx, by = aff8
        aff_all = batch_to_affine(raw_jac)
        table = []
        for w in range(nbytes):
            table.append([None] + aff_all[w * 255 : (w + 1) * 255])

        def mul_table_jac(scalar):
            bs = scalar.to_bytes(nbytes, "little")
            first = True
            X1 = Y1 = Z1 = 0
            for w, bval in enumerate(bs):
                if bval:
                    pt = table[w][bval]
                    if pt is None:
                        continue
                    if first:
                        X1, Y1, Z1 = pt[0], pt[1], 1
                        first = False
                    else:
                        X1, Y1, Z1 = add_jac_aff(X1, Y1, Z1, pt[0], pt[1])
            return (0, 1, 0) if first else (X1, Y1, Z1)

        return mul_table_jac

    return add, mul, dbl_jac, add_jac_aff, mul_small_jac, batch_to_affine, build_radix256_table


def _validate_curve_and_generator(p, a, b, gx, gy, n):
    if p <= 3 or p % 2 == 0 or not is_probable_prime(p) or not (4 * a**3 + 27 * b * b) % p:
        raise ValueError("expected a nonsingular curve over an odd prime p > 3")
    if not (0 <= gx < p and 0 <= gy < p) or (gy * gy - gx**3 - a * gx - b) % p:
        raise ValueError("invalid generator coordinates")
    if n <= 1:
        raise ValueError("check order, factor, limit and direction")
    ops = _make_ec_ops(p, a)
    mul = ops[1]
    G = (gx, gy)
    if mul(n, G) is not None:
        raise ValueError("nG must be infinity")
    return (G, *ops)


def evaluate_requirements(
    *,
    p,
    a,
    b,
    gx,
    gy,
    n,
    H,
    divisor=None,
    reference_point=None,
    target_a=ORIG_A,
    target_b=ORIG_B,
    target_c=ORIG_C,
):
    """Evaluate Sections 1-5 separately on candidate point H = (x, y)."""
    curve_prime = p > 3 and p % 2 == 1 and is_probable_prime(p)
    nonsingular = curve_prime and ((4 * a**3 + 27 * b * b) % p != 0)
    on_curve = (
        nonsingular
        and H is not None
        and 0 <= H[0] < p
        and 0 <= H[1] < p
        and (H[1] * H[1] - H[0] ** 3 - a * H[0] - b) % p == 0
    )

    _, mul, *_ = _make_ec_ops(p, a)
    G = (gx, gy)
    ref = G if reference_point is None else reference_point
    in_subgroup = on_curve and (mul(n, H) is None)
    coprime = divisor is not None and gcd(divisor, n) == 1
    reproduces_ref = in_subgroup and coprime and mul(divisor % n, H) == ref

    if H is None:
        coeffs = None
        phi9 = None
        matches_ac = False
        matches_b = False
        matches_s0 = False
    else:
        x = H[0]
        coeffs = decompose_poly(x)
        phi9 = phi9_remainder(x)
        matches_ac = coeffs["A"] == target_a and coeffs["C"] == target_c
        matches_b = coeffs["B"] == target_b
        matches_s0 = coeffs["D"] == 0 and matches_ac and matches_b

    return {
        "curve_valid": on_curve,
        "group_valid": in_subgroup and (reproduces_ref if divisor is not None else True),
        "in_subgroup": in_subgroup,
        "coprime_divisor": coprime,
        "exact_division_match": reproduces_ref,
        "polynomial": (
            None
            if coeffs is None
            else {
                "D": hex(coeffs["D"]),
                "A": hex(coeffs["A"]),
                "B": hex(coeffs["B"]),
                "C": hex(coeffs["C"]),
                "matches_framing_ac": matches_ac,
                "matches_shared_b": matches_b,
                "matches_exact_s0": matches_s0,
            }
        ),
        "phi9_remainder": None if phi9 is None else hex(phi9),
        "claims": {
            "valid_point": on_curve,
            "valid_division_point": reproduces_ref,
            "valid_framing_layout": on_curve and matches_ac,
            "valid_original_polynomial": on_curve and matches_b and matches_ac,
        },
    }


def walk(*, p, a, b, gx, gy, n, S, factor=2, direction="both", limit=32):
    """Return first match and signed step (negative for division), or a status."""
    if factor < 2 or limit < 0 or direction not in ("both", "mul", "div"):
        raise ValueError("check order, factor, limit and direction")
    if direction != "mul" and gcd(factor, n) != 1:
        raise ValueError("division requires a factor coprime to n")

    G, _, mul, _, _, mul_small_jac, batch_to_affine, _ = _validate_curve_and_generator(
        p, a, b, gx, gy, n
    )

    x = S % p
    if pow((x**3 + a * x + b) % p, (p - 1) // 2, p) == p - 1:
        return {"status": "no point at target x", "target": hex(x)}

    def match(step, P):
        return dict(status="aligned", step=step, x=hex(P[0]), y=hex(P[1]))

    if gx == x:
        return match(0, G)
    if limit == 0:
        return dict(status="limit reached", steps=0, target=hex(x))

    block_size = 2048
    mul_active = direction != "div"
    div_active = direction != "mul"
    k_mul = factor % n
    inv_factor = pow(factor, -1, n) if div_active else None

    mul_curr = G
    div_curr = G
    done = 0

    while done < limit and (mul_active or div_active):
        chunk = min(block_size, limit - done)
        mul_pts = None
        div_pts = None

        if mul_active:
            if k_mul == 0:
                mul_pts = [None] * chunk
            else:
                jacs = []
                J = (mul_curr[0], mul_curr[1], 1)
                for _ in range(chunk):
                    J = mul_small_jac(k_mul, J)
                    jacs.append(J)
                mul_pts = batch_to_affine(jacs)

        if div_active:
            inv_chunk = pow(inv_factor, chunk, n)
            end_pt = mul(inv_chunk, div_curr)
            if end_pt is None:
                div_pts = []
                cur = div_curr
                for _ in range(chunk):
                    cur = mul(inv_factor, cur)
                    div_pts.append(cur)
            else:
                rev_jacs = [(end_pt[0], end_pt[1], 1)]
                J = rev_jacs[0]
                for _ in range(chunk - 1):
                    J = mul_small_jac(factor, J)
                    rev_jacs.append(J)
                rev_jacs.reverse()
                div_pts = batch_to_affine(rev_jacs)

        for i in range(chunk):
            step = done + i + 1
            if mul_active:
                prev = mul_curr if i == 0 else mul_pts[i - 1]
                Q = mul_pts[i]
                if Q is not None and Q[0] == x:
                    return match(step, Q)
                if Q is None or Q == G or Q == prev:
                    mul_active = False
            if div_active:
                prev = div_curr if i == 0 else div_pts[i - 1]
                Q = div_pts[i]
                if Q is not None and Q[0] == x:
                    return match(-step, Q)
                if Q is None or Q == G or Q == prev:
                    div_active = False
            if not mul_active and not div_active:
                return dict(status="walk exhausted", steps=step, target=hex(x))

        if mul_active:
            mul_curr = mul_pts[-1]
        if div_active:
            div_curr = div_pts[-1]
        done += chunk

    return dict(status="limit reached", steps=limit, target=hex(x))


def walk_requirements(
    *,
    p,
    a,
    b,
    gx,
    gy,
    n,
    S=None,
    factor=2,
    direction="div",
    step_mode="divisor",
    criterion="framing",
    start="G",
    limit=200000,
    require_phi9_zero=False,
    target_a=ORIG_A,
    target_b=ORIG_B,
    target_c=ORIG_C,
):
    """Walk via point division/multiplication until H satisfies the chosen criterion.

    Default step_mode="divisor" performs sequential integer division/multiplication:
      division:       G, G/2, G/3, G/4, ...  where [d]H = G for d = 1, 2, 3, ...
      multiplication: G, 2G, 3G, 4G, ...
    """
    if limit < 0 or direction not in ("both", "mul", "div"):
        raise ValueError("check limit and direction")
    if step_mode not in ("divisor", "power"):
        raise ValueError("step_mode must be 'divisor' or 'power'")
    if criterion not in ("framing", "shared_b", "original", "s0", "target_s"):
        raise ValueError("unknown criterion")
    if start not in ("G", "S"):
        raise ValueError("start must be 'G' or 'S'")
    if step_mode == "power":
        if factor < 2:
            raise ValueError("factor must be >= 2")
        if direction != "mul" and gcd(factor, n) != 1:
            raise ValueError("division requires a factor coprime to n")

    (
        G,
        _,
        mul,
        _,
        add_jac_aff,
        mul_small_jac,
        batch_to_affine,
        build_radix256_table,
    ) = _validate_curve_and_generator(p, a, b, gx, gy, n)

    if start == "S":
        if S is None:
            raise ValueError("start='S' requires S")
        xs = S % p
        ys = sqrt_mod_p(xs**3 + a * xs + b, p)
        if ys is None:
            return {
                "status": "observed S is not a valid curve point",
                "target": hex(xs),
                "claims": {
                    "valid_point": False,
                    "valid_division_point": False,
                    "valid_framing_layout": False,
                    "valid_original_polynomial": False,
                },
            }
        P0 = (xs, ys)
        if mul(n, P0) is not None:
            return {
                "status": "observed S point is outside generator subgroup",
                "target": hex(xs),
                "claims": {
                    "valid_point": True,
                    "valid_division_point": False,
                    "valid_framing_layout": False,
                    "valid_original_polynomial": False,
                },
            }
    else:
        P0 = G

    target_x = None if S is None else (S % p)
    if criterion == "target_s":
        if target_x is None:
            raise ValueError("criterion='target_s' requires S")
        if sqrt_mod_p(target_x**3 + a * target_x + b, p) is None:
            return {
                "status": "no point at target x",
                "target": hex(target_x),
                "claims": {
                    "valid_point": False,
                    "valid_division_point": False,
                    "valid_framing_layout": False,
                    "valid_original_polynomial": False,
                },
            }

    if criterion in ("framing", "original", "s0") and p <= (target_a << 156):
        return {
            "status": "impossible on field width",
            "reason": f"p ({p.bit_length()} bits) <= target A * 16^39 ({hex(target_a << 156)})",
            "p_bits": p.bit_length(),
        }
    if criterion == "s0" and p <= S0:
        return {
            "status": "impossible on field width",
            "reason": "p <= S0",
            "p_bits": p.bit_length(),
        }

    b_mask = (1 << 152) - 1

    def satisfies(x):
        if criterion == "target_s":
            ok = x == target_x
        elif criterion == "framing":
            ok = (x & 0xF) == target_c and ((x >> 156) & 0xFFF) == target_a
        elif criterion == "shared_b":
            ok = ((x >> 4) & b_mask) == target_b
        elif criterion == "original":
            ok = (
                (x & 0xF) == target_c
                and ((x >> 156) & 0xFFF) == target_a
                and ((x >> 4) & b_mask) == target_b
            )
        else:  # "s0"
            ok = x == S0
        if ok and require_phi9_zero:
            return phi9_remainder(x) == 0
        return ok

    def build_hit(step, divisor_mod_n, P, divisor_label=None):
        audit = evaluate_requirements(
            p=p,
            a=a,
            b=b,
            gx=gx,
            gy=gy,
            n=n,
            H=P,
            divisor=divisor_mod_n,
            reference_point=P0,
            target_a=target_a,
            target_b=target_b,
            target_c=target_c,
        )
        res = {
            "status": "satisfied",
            "criterion": criterion,
            "start": start,
            "step_mode": step_mode,
            "step": step,
            "x": hex(P[0]),
            "y": hex(P[1]),
        }
        if divisor_label is not None:
            res["divisor"] = divisor_label
        res.update(audit)
        return res

    if satisfies(P0[0]):
        return build_hit(0, 1, P0, 1)
    if limit == 0:
        return {"status": "limit reached", "steps": 0, "criterion": criterion}

    if step_mode == "divisor":
        mul_active = direction != "div"
        div_active = direction != "mul"
        mul_table_jac = build_radix256_table(P0, n.bit_length()) if div_active else None
        mul_J = (P0[0], P0[1], 1) if mul_active else None

        block_size = 1024
        max_d = limit + 1
        d_cur = 2
        while d_cur <= max_d and (mul_active or div_active):
            ds = list(range(d_cur, min(max_d + 1, d_cur + block_size)))
            d_cur += block_size

            div_xs = div_zinvs = div_jacs = None
            if div_active:
                div_valid = [gcd(d, n) == 1 for d in ds]
                coprime_ds = [d for d, ok in zip(ds, div_valid) if ok]
                if coprime_ds:
                    prefs = []
                    acc = 1
                    for d in coprime_ds:
                        acc = (acc * d) % n
                        prefs.append(acc)
                    inv_acc = pow(acc, -1, n)
                    invs = [0] * len(coprime_ds)
                    for pos in range(len(coprime_ds) - 1, -1, -1):
                        prev = prefs[pos - 1] if pos > 0 else 1
                        invs[pos] = (inv_acc * prev) % n
                        inv_acc = (inv_acc * coprime_ds[pos]) % n
                    c_jacs = [mul_table_jac(k) for k in invs]
                    c_xs, c_zinvs = batch_to_affine(c_jacs, x_only=True)
                    div_jacs = [None] * len(ds)
                    div_xs = [None] * len(ds)
                    div_zinvs = [0] * len(ds)
                    it = 0
                    for idx, ok in enumerate(div_valid):
                        if ok:
                            div_jacs[idx] = c_jacs[it]
                            div_xs[idx] = c_xs[it]
                            div_zinvs[idx] = c_zinvs[it]
                            it += 1
                else:
                    div_xs = [None] * len(ds)

            mul_xs = mul_zinvs = mul_jacs = None
            if mul_active:
                mul_jacs = []
                p0x, p0y = P0
                for _ in ds:
                    mul_J = add_jac_aff(mul_J[0], mul_J[1], mul_J[2], p0x, p0y)
                    mul_jacs.append(mul_J)
                mul_xs, mul_zinvs = batch_to_affine(mul_jacs, x_only=True)

            for idx, d in enumerate(ds):
                step = d - 1
                if div_active:
                    x_val = div_xs[idx]
                    if x_val is not None and satisfies(x_val):
                        zi = div_zinvs[idx]
                        y_val = (div_jacs[idx][1] * ((zi * zi) % p) * zi) % p
                        return build_hit(-step, d, (x_val, y_val), d)
                if mul_active:
                    x_val = mul_xs[idx]
                    if x_val is None:
                        mul_active = False
                    elif satisfies(x_val):
                        zi = mul_zinvs[idx]
                        y_val = (mul_jacs[idx][1] * ((zi * zi) % p) * zi) % p
                        div_back = pow(d, -1, n) if gcd(d, n) == 1 else None
                        return build_hit(step, div_back, (x_val, y_val), f"1/{d}")
                if d >= n:
                    return {"status": "walk exhausted", "steps": step, "criterion": criterion}

        return {"status": "limit reached", "steps": limit, "criterion": criterion}

    block_size = 2048
    mul_active = direction != "div"
    div_active = direction != "mul"
    k_mul = factor % n
    inv_factor = pow(factor, -1, n) if div_active else None
    mul_curr = P0
    div_curr = P0
    done = 0

    while done < limit and (mul_active or div_active):
        chunk = min(block_size, limit - done)
        mul_pts = None
        div_pts = None

        if mul_active:
            jacs = []
            J = (mul_curr[0], mul_curr[1], 1)
            for _ in range(chunk):
                J = mul_small_jac(k_mul, J)
                jacs.append(J)
            mul_pts = batch_to_affine(jacs)

        if div_active:
            inv_chunk = pow(inv_factor, chunk, n)
            end_pt = mul(inv_chunk, div_curr)
            rev_jacs = [(end_pt[0], end_pt[1], 1)]
            J = rev_jacs[0]
            for _ in range(chunk - 1):
                J = mul_small_jac(factor, J)
                rev_jacs.append(J)
            rev_jacs.reverse()
            div_pts = batch_to_affine(rev_jacs)

        for i in range(chunk):
            step = done + i + 1
            if div_active:
                prev = div_curr if i == 0 else div_pts[i - 1]
                Q = div_pts[i]
                if Q is not None and satisfies(Q[0]):
                    label = factor**step if step <= 53 and factor == 2 else f"{factor}^{step}"
                    return build_hit(-step, pow(factor, step, n), Q, label)
                if Q is None or Q == P0 or Q == prev:
                    div_active = False
            if mul_active:
                prev = mul_curr if i == 0 else mul_pts[i - 1]
                Q = mul_pts[i]
                if Q is not None and satisfies(Q[0]):
                    div_mod = pow(factor, -step, n) if gcd(factor, n) == 1 else None
                    return build_hit(step, div_mod, Q, f"{factor}^{-step}")
                if Q is None or Q == P0 or Q == prev:
                    mul_active = False
            if not mul_active and not div_active:
                return {"status": "walk exhausted", "steps": step, "criterion": criterion}

        if mul_active:
            mul_curr = mul_pts[-1]
        if div_active:
            div_curr = div_pts[-1]
        done += chunk

    return {"status": "limit reached", "steps": limit, "criterion": criterion}


def crt_reconstruct(congruences):
    """Solve x == r_i (mod m_i) for pairwise coprime moduli m_i."""
    M = 1
    for _, m in congruences:
        if gcd(M, m) != 1:
            raise ValueError("CRT moduli must be pairwise coprime")
        M *= m
    total = 0
    for r, m in congruences:
        Mi = M // m
        total = (total + (r % m) * Mi * pow(Mi, -1, m)) % M
    return total, M


def audit_family_results(results, primes_by_curve):
    """Section 5 cross-curve audit: distinguish common polynomial vs post-hoc CRT."""
    matched = {
        name: res for name, res in results.items()
        if res.get("status") in ("satisfied", "aligned") and "x" in res
    }
    b_values = {}
    congruences = []
    for name, res in matched.items():
        x = number(res["x"])
        coeffs = decompose_poly(x)
        b_values[name] = hex(coeffs["B"])
        congruences.append((x, primes_by_curve[name]))

    unique_bs = sorted(set(b_values.values()))
    shared_b_across_matched = len(b_values) >= 2 and len(unique_bs) == 1

    crt_info = None
    if len(congruences) >= 2:
        s_plain, _ = crt_reconstruct(congruences)
        plain_poly = decompose_poly(s_plain)
        s_pinned, _ = crt_reconstruct(congruences + [(S0, 1 << 168)])
        pinned_poly = decompose_poly(s_pinned)
        crt_info = {
            "pure_crt_S": hex(s_plain),
            "pure_crt_bits": s_plain.bit_length(),
            "pure_crt_preserves_framing_ac": (
                plain_poly["A"] == ORIG_A and plain_poly["C"] == ORIG_C
            ),
            "pure_crt_preserves_orig_b": plain_poly["B"] == ORIG_B,
            "pinned_16e42_crt_S": hex(s_pinned),
            "pinned_16e42_crt_bits": s_pinned.bit_length(),
            "pinned_16e42_preserves_s0_low168": (
                pinned_poly["A"] == ORIG_A
                and pinned_poly["B"] == ORIG_B
                and pinned_poly["C"] == ORIG_C
            ),
        }

    return {
        "matched_curves": list(matched.keys()),
        "distinct_B_blocks": len(unique_bs),
        "shared_152bit_B_across_family": shared_b_across_matched,
        "B_by_curve": b_values,
        "common_construction_evidence": (
            shared_b_across_matched
            and len({res.get("divisor", res.get("step")) for res in matched.values()}) == 1
        ),
        "crt_distinction": crt_info,
    }


def number(value):
    return int(value, 0) if isinstance(value, str) else value


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", type=Path, nargs="?", default=Path(__file__).with_name("k1.json"))
    parser.add_argument("--curve", help="only check this named curve")
    parser.add_argument("--S", type=number, help="override the integer in the file")
    parser.add_argument("--factor", type=number, default=2)
    parser.add_argument("--direction", choices=["mul", "div", "both"], default="both")
    parser.add_argument("--limit", type=int, default=32, help="steps per direction")
    parser.add_argument(
        "--mode",
        choices=["target", "requirements"],
        default="target",
        help="'target' matches x == S %% p; 'requirements' walks until polynomial/curve criteria hold",
    )
    parser.add_argument(
        "--step-mode",
        choices=["divisor", "power"],
        default="divisor",
        help="'divisor' (default) walks G, G/2, G/3, ... (and G, 2G, 3G, ...); 'power' walks factor^(±step)",
    )
    parser.add_argument(
        "--criterion",
        choices=["framing", "shared_b", "original", "s0", "target_s"],
        default="framing",
        help="polynomial/target criterion for --mode requirements",
    )
    parser.add_argument(
        "--start",
        choices=["G", "S"],
        default="G",
        help="start walk from generator G or from lifted S %% p point",
    )
    parser.add_argument(
        "--require-phi9-zero",
        action="store_true",
        help="additionally require x(u) mod (u^6 + u^3 + 1) == 0 over GF(2)",
    )
    parser.add_argument(
        "--audit-family",
        action="store_true",
        help="print cross-curve common-construction and CRT distinction summary",
    )
    args = parser.parse_args()
    try:
        data = json.loads(args.config.read_text())
        S = number(data["S"]) if args.S is None and "S" in data else args.S
        curves = data["curves"]
        selected = [args.curve] if args.curve else list(curves.keys())
        results = {}
        primes = {}
        for name in selected:
            params = {key: number(v) for key, v in curves[name].items()}
            primes[name] = params["p"]
            if args.mode == "target":
                res = walk(
                    **params,
                    S=S,
                    factor=args.factor,
                    direction=args.direction,
                    limit=args.limit,
                )
            else:
                res = walk_requirements(
                    **params,
                    S=S,
                    factor=args.factor,
                    direction=args.direction,
                    step_mode=args.step_mode,
                    criterion=args.criterion,
                    start=args.start,
                    limit=args.limit,
                    require_phi9_zero=args.require_phi9_zero,
                )
            results[name] = res
            print(name, json.dumps(res))
        if args.audit_family:
            print("family_audit", json.dumps(audit_family_results(results, primes)))
    except (OSError, KeyError, ValueError, TypeError) as error:
        parser.error(str(error))
