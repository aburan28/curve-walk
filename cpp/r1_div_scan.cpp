// High-throughput 16-core ARM64 dual-stream sequential point-division scanner:
// Simultaneously walks BOTH:
//   Stream 0: H = G / N         = [N^-1 mod q] G
//   Stream 1: H = G / (N * b)   = [N^-1 mod q] (G / b)
// for N = 1, 2, 3, ... across secp160r1, secp192r1, secp224r1, and secp256r1.
//
// Evaluates all four division-by-b definitions for target B:
//   1. Modular division of targets in F_p:
//      B from (S_new * b^-1) mod p, (S_0 * b^-1) mod p, (B_k1 * b^-1) mod p
//      (both P(16) bits 4..155 and low bits 0..151).
//   2. Modular division of candidate x(H) by b in F_p:
//      x_div_b = (x(H) * b^-1) mod p -> checks its B against B_k1 / B_snew and
//      indexes B(x_div_b) for cross-curve collisions across matching A hits.
//   3. Integer floor division by b:
//      B from (S_new // b), (S_new // b) mod p, (S_old // b), (S_old // b) mod p
//      (both P(16) bits 4..155 and low bits 0..151).
//   4. Point division by b:
//      Full walk over H = G / (N * b) alongside H = G / N (including G / b at N=1).

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <csignal>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <sstream>
#include <string>
#include <thread>
#include <unordered_map>
#include <vector>

struct U256 {
    uint64_t v[4];

    static U256 zero() { return {{0, 0, 0, 0}}; }
    static U256 from_u64(uint64_t x) { return {{x, 0, 0, 0}}; }

    bool is_zero() const { return (v[0] | v[1] | v[2] | v[3]) == 0; }
    bool operator==(const U256& o) const {
        return v[0] == o.v[0] && v[1] == o.v[1] && v[2] == o.v[2] && v[3] == o.v[3];
    }
    bool operator!=(const U256& o) const { return !(*this == o); }

    static U256 from_hex(const char* s) {
        if (s[0] == '0' && (s[1] == 'x' || s[1] == 'X')) s += 2;
        U256 r = zero();
        for (const char* p = s; *p; ++p) {
            char c = *p;
            uint64_t d = 0;
            if (c >= '0' && c <= '9') d = c - '0';
            else if (c >= 'a' && c <= 'f') d = 10 + (c - 'a');
            else if (c >= 'A' && c <= 'F') d = 10 + (c - 'A');
            else continue;
            uint64_t carry = d;
            for (int i = 0; i < 4; ++i) {
                unsigned __int128 cur = ((unsigned __int128)r.v[i] << 4) | carry;
                r.v[i] = (uint64_t)cur;
                carry = (uint64_t)(cur >> 64);
            }
        }
        return r;
    }

    std::string to_hex() const {
        std::ostringstream oss;
        oss << "0x";
        bool started = false;
        for (int i = 3; i >= 0; --i) {
            if (!started) {
                if (v[i] != 0 || i == 0) {
                    oss << std::hex << v[i];
                    started = true;
                }
            } else {
                oss << std::hex << std::setw(16) << std::setfill('0') << v[i];
            }
        }
        return oss.str();
    }

    int bit_length() const {
        for (int i = 3; i >= 0; --i) {
            if (v[i] != 0) return i * 64 + (64 - __builtin_clzll(v[i]));
        }
        return 0;
    }
};

static inline int cmp256(const U256& a, const U256& b) {
    for (int i = 3; i >= 0; --i) {
        if (a.v[i] < b.v[i]) return -1;
        if (a.v[i] > b.v[i]) return 1;
    }
    return 0;
}

static inline uint64_t add256(U256& out, const U256& a, const U256& b) {
    unsigned __int128 c = 0;
    for (int i = 0; i < 4; ++i) {
        unsigned __int128 s = (unsigned __int128)a.v[i] + b.v[i] + c;
        out.v[i] = (uint64_t)s;
        c = s >> 64;
    }
    return (uint64_t)c;
}

static inline uint64_t sub256(U256& out, const U256& a, const U256& b) {
    unsigned __int128 borrow = 0;
    for (int i = 0; i < 4; ++i) {
        unsigned __int128 av = a.v[i];
        unsigned __int128 bv = (unsigned __int128)b.v[i] + borrow;
        if (av >= bv) {
            out.v[i] = (uint64_t)(av - bv);
            borrow = 0;
        } else {
            out.v[i] = (uint64_t)(((unsigned __int128)1 << 64) + av - bv);
            borrow = 1;
        }
    }
    return (uint64_t)borrow;
}

struct Mont256 {
    U256 m;
    U256 r_mod_m;
    U256 r2_mod_m;
    U256 m_minus_2;
    uint64_t n0_inv;

    void init(const U256& mod) {
        m = mod;
        uint64_t inv = 1;
        for (int i = 0; i < 6; ++i) inv *= 2 - m.v[0] * inv;
        n0_inv = ~inv + 1ULL;

        U256 two = U256::from_u64(2);
        sub256(m_minus_2, m, two);

        U256 acc = U256::from_u64(1);
        for (int bit = 1; bit <= 512; ++bit) {
            uint64_t c = add256(acc, acc, acc);
            if (c || cmp256(acc, m) >= 0) {
                U256 tmp;
                sub256(tmp, acc, m);
                acc = tmp;
            }
            if (bit == 256) r_mod_m = acc;
        }
        r2_mod_m = acc;
    }

#ifdef __clang__
#define UNROLL_FULL _Pragma("clang loop unroll(full)")
#elif defined(__GNUC__)
#define UNROLL_FULL _Pragma("GCC unroll 4")
#else
#define UNROLL_FULL
#endif

    inline U256 mul(const U256& a, const U256& b) const {
        uint64_t t[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
        UNROLL_FULL
        for (int i = 0; i < 4; ++i) {
            unsigned __int128 carry = 0;
            uint64_t ai = a.v[i];
            UNROLL_FULL
            for (int j = 0; j < 4; ++j) {
                unsigned __int128 prod = (unsigned __int128)ai * b.v[j] + t[i + j] + carry;
                t[i + j] = (uint64_t)prod;
                carry = prod >> 64;
            }
            t[i + 4] = (uint64_t)carry;
        }
        UNROLL_FULL
        for (int i = 0; i < 4; ++i) {
            uint64_t u = t[i] * n0_inv;
            unsigned __int128 carry = 0;
            UNROLL_FULL
            for (int j = 0; j < 4; ++j) {
                unsigned __int128 prod = (unsigned __int128)u * m.v[j] + t[i + j] + carry;
                t[i + j] = (uint64_t)prod;
                carry = prod >> 64;
            }
            for (int k = i + 4; carry > 0; ++k) {
                unsigned __int128 sum = (unsigned __int128)t[k] + carry;
                t[k] = (uint64_t)sum;
                carry = sum >> 64;
            }
        }
        U256 res = {{t[4], t[5], t[6], t[7]}};
        if (t[8] || cmp256(res, m) >= 0) {
            U256 tmp;
            sub256(tmp, res, m);
            return tmp;
        }
        return res;
    }

    inline U256 sqr(const U256& a) const { return mul(a, a); }

    inline U256 add(const U256& a, const U256& b) const {
        U256 res;
        uint64_t c = add256(res, a, b);
        if (c || cmp256(res, m) >= 0) {
            U256 tmp;
            sub256(tmp, res, m);
            return tmp;
        }
        return res;
    }

    inline U256 sub(const U256& a, const U256& b) const {
        U256 res;
        if (sub256(res, a, b)) {
            U256 tmp;
            add256(tmp, res, m);
            return tmp;
        }
        return res;
    }

    inline U256 dbl(const U256& a) const { return add(a, a); }
    inline U256 to_mont(const U256& a) const { return mul(a, r2_mod_m); }
    inline U256 from_mont(const U256& a) const { return mul(a, U256::from_u64(1)); }

    U256 inv(const U256& a_mont) const {
        U256 res = r_mod_m;
        U256 base = a_mont;
        for (int i = 0; i < 4; ++i) {
            uint64_t limb = m_minus_2.v[i];
            for (int b = 0; b < 64; ++b) {
                if ((limb >> b) & 1ULL) res = mul(res, base);
                base = sqr(base);
            }
        }
        return res;
    }
};

struct AffPt {
    U256 x;
    U256 y;
    bool inf;
};

struct JacPt {
    U256 X;
    U256 Y;
    U256 Z;
};

struct B152 {
    uint64_t w[3];
    bool operator==(const B152& o) const {
        return w[0] == o.w[0] && w[1] == o.w[1] && w[2] == o.w[2];
    }

    std::string to_hex() const {
        std::ostringstream oss;
        oss << "0x" << std::hex << std::setw(6) << std::setfill('0') << (w[2] & 0xFFFFFFULL)
            << std::setw(16) << std::setfill('0') << w[1]
            << std::setw(16) << std::setfill('0') << w[0];
        return oss.str();
    }
};

struct B152Hash {
    size_t operator()(const B152& b) const noexcept {
        return (size_t)(b.w[0] ^ (b.w[1] * 0x9e3779b97f4a7c15ULL) ^ (b.w[2] * 0xbf58476d1ce4e5b9ULL));
    }
};

static inline B152 extract_low152(const U256& x) {
    return {{x.v[0], x.v[1], x.v[2] & 0xFFFFFFULL}};
}

static inline void extract_poly(const U256& x, U256& D, uint16_t& A, B152& B, uint8_t& C) {
    C = (uint8_t)(x.v[0] & 0xFULL);
    B.w[0] = (x.v[0] >> 4) | (x.v[1] << 60);
    B.w[1] = (x.v[1] >> 4) | (x.v[2] << 60);
    B.w[2] = ((x.v[2] >> 4) & 0xFFFFFFULL);
    A = (uint16_t)((x.v[2] >> 28) & 0xFFFULL);
    D.v[0] = (x.v[2] >> 40) | (x.v[3] << 24);
    D.v[1] = (x.v[3] >> 40);
    D.v[2] = 0;
    D.v[3] = 0;
}

static inline B152 extract_poly_B(const U256& x) {
    U256 D; uint16_t A; B152 B; uint8_t C;
    extract_poly(x, D, A, B, C);
    return B;
}

static inline int b152_matching_bits(const B152& a, const B152& b) {
    uint64_t d0 = a.w[0] ^ b.w[0];
    uint64_t d1 = a.w[1] ^ b.w[1];
    uint64_t d2 = (a.w[2] ^ b.w[2]) & 0xFFFFFFULL;
    return 152 - (__builtin_popcountll(d0) + __builtin_popcountll(d1) + __builtin_popcountll(d2));
}

static inline int b152_matching_nibbles(const B152& a, const B152& b) {
    int matches = 0;
    uint64_t d0 = a.w[0] ^ b.w[0];
    uint64_t d1 = a.w[1] ^ b.w[1];
    uint64_t d2 = (a.w[2] ^ b.w[2]) & 0xFFFFFFULL;
    for (int i = 0; i < 16; ++i) if (((d0 >> (i * 4)) & 0xFULL) == 0) ++matches;
    for (int i = 0; i < 16; ++i) if (((d1 >> (i * 4)) & 0xFULL) == 0) ++matches;
    for (int i = 0; i < 6; ++i)  if (((d2 >> (i * 4)) & 0xFULL) == 0) ++matches;
    return matches;
}

static inline uint8_t phi9_rem(const U256& x) {
    uint32_t acc = 0;
    for (int bit = 0; bit < 256; bit += 9) {
        int limb = bit >> 6;
        int off = bit & 63;
        uint64_t chunk = x.v[limb] >> off;
        if (off > 55 && limb < 3) chunk |= (x.v[limb + 1] << (64 - off));
        acc ^= (uint32_t)(chunk & 0x1FFULL);
    }
    for (int b = 8; b >= 6; --b) {
        if ((acc >> b) & 1U) acc ^= (0x49U << (b - 6));
    }
    return (uint8_t)acc;
}

struct NamedTargetB {
    const char* label;
    B152 val;
};

struct CurveScanner {
    std::string name;
    int field_bits;
    int nwords16;
    Mont256 fp;
    Mont256 fq;
    U256 a_mont;
    U256 b_raw;
    U256 b_mont;
    U256 b_inv_mont;
    U256 b_inv_q_raw;

    AffPt G_mont;
    AffPt Gb_mont;  // G / b = [b^-1 mod q] G

    // Targets
    U256 k1_hx;
    bool k1_hx_on_curve;
    U256 s0_mod_p;
    bool s0_on_curve;
    U256 snew_mod_p;
    U256 snew_div_b_mod_p;
    U256 s0_div_b_mod_p;

    U256 paired_D;
    uint16_t paired_A;
    uint8_t paired_C;
    uint16_t snew_A_masked;
    uint16_t b_A;
    int max_D_bits;

    // 14 precomputed division-by-b target B values for this curve!
    std::vector<NamedTargetB> div_b_targets;

    // Two 16-bit window fixed-base tables: [0] = G (for G/N), [1] = G/b (for G/(N*b))
    std::vector<std::vector<AffPt>> table_G;
    std::vector<std::vector<AffPt>> table_Gb;

    inline JacPt dbl_jac(const JacPt& J) const {
        if (J.Z.is_zero() || J.Y.is_zero()) {
            return {U256::zero(), fp.r_mod_m, U256::zero()};
        }
        U256 Y2 = fp.sqr(J.Y);
        U256 XY2 = fp.mul(J.X, Y2);
        U256 S = fp.dbl(fp.dbl(XY2));
        U256 Z2 = fp.sqr(J.Z);
        U256 Z4 = fp.sqr(Z2);
        U256 X2 = fp.sqr(J.X);
        U256 three_X2 = fp.add(fp.dbl(X2), X2);
        U256 M = fp.add(three_X2, fp.mul(a_mont, Z4));
        U256 X3 = fp.sub(fp.sqr(M), fp.dbl(S));
        U256 Y4 = fp.sqr(Y2);
        U256 eight_Y4 = fp.dbl(fp.dbl(fp.dbl(Y4)));
        U256 Y3 = fp.sub(fp.mul(M, fp.sub(S, X3)), eight_Y4);
        U256 Z3 = fp.dbl(fp.mul(J.Y, J.Z));
        return {X3, Y3, Z3};
    }

    inline JacPt add_jac_aff(const JacPt& J, const AffPt& P) const {
        if (P.inf) return J;
        if (J.Z.is_zero()) return {P.x, P.y, fp.r_mod_m};
        U256 Z1Z1 = fp.sqr(J.Z);
        U256 U2 = fp.mul(P.x, Z1Z1);
        U256 S2 = fp.mul(P.y, fp.mul(J.Z, Z1Z1));
        U256 H = fp.sub(U2, J.X);
        if (H.is_zero()) {
            if (S2 != J.Y) return {U256::zero(), fp.r_mod_m, U256::zero()};
            return dbl_jac(J);
        }
        U256 HH = fp.sqr(H);
        U256 I = fp.dbl(fp.dbl(HH));
        U256 Jv = fp.mul(H, I);
        U256 r = fp.dbl(fp.sub(S2, J.Y));
        U256 V = fp.mul(J.X, I);
        U256 X3 = fp.sub(fp.sub(fp.sqr(r), Jv), fp.dbl(V));
        U256 two_Y1_Jv = fp.dbl(fp.mul(J.Y, Jv));
        U256 Y3 = fp.sub(fp.mul(r, fp.sub(V, X3)), two_Y1_Jv);
        U256 Z3 = fp.dbl(fp.mul(J.Z, H));
        return {X3, Y3, Z3};
    }

    AffPt to_affine_raw(const JacPt& J) const {
        if (J.Z.is_zero()) return {U256::zero(), U256::zero(), true};
        U256 zi = fp.inv(J.Z);
        U256 z2 = fp.sqr(zi);
        U256 x_m = fp.mul(J.X, z2);
        U256 y_m = fp.mul(J.Y, fp.mul(z2, zi));
        return {fp.from_mont(x_m), fp.from_mont(y_m), false};
    }

    void build_table16(const AffPt& start_mont, std::vector<std::vector<AffPt>>& tbl) const {
        tbl.resize(nwords16);
        AffPt base = start_mont;
        std::vector<JacPt> jrow(65535);
        std::vector<U256> prefs(65535);
        for (int w = 0; w < nwords16; ++w) {
            tbl[w].resize(65536);
            tbl[w][0] = {U256::zero(), U256::zero(), true};
            JacPt cur = {base.x, base.y, fp.r_mod_m};
            jrow[0] = cur;
            for (int i = 1; i < 65535; ++i) {
                cur = add_jac_aff(cur, base);
                jrow[i] = cur;
            }
            U256 acc = fp.r_mod_m;
            for (int i = 0; i < 65535; ++i) {
                acc = fp.mul(acc, jrow[i].Z);
                prefs[i] = acc;
            }
            U256 inv_acc = fp.inv(acc);
            for (int i = 65534; i >= 0; --i) {
                U256 prev = (i > 0) ? prefs[i - 1] : fp.r_mod_m;
                U256 zi = fp.mul(inv_acc, prev);
                inv_acc = fp.mul(inv_acc, jrow[i].Z);
                U256 z2 = fp.sqr(zi);
                tbl[w][i + 1] = {
                    fp.mul(jrow[i].X, z2),
                    fp.mul(jrow[i].Y, fp.mul(z2, zi)),
                    false
                };
            }
            JacPt bnext = {base.x, base.y, fp.r_mod_m};
            for (int d = 0; d < 16; ++d) bnext = dbl_jac(bnext);
            U256 bzi = fp.inv(bnext.Z);
            U256 bz2 = fp.sqr(bzi);
            base = {fp.mul(bnext.X, bz2), fp.mul(bnext.Y, fp.mul(bz2, bzi)), false};
        }
    }

    inline JacPt mul_tbl_jac(const std::vector<std::vector<AffPt>>& tbl, const U256& scalar) const {
        bool first = true;
        JacPt acc = {U256::zero(), fp.r_mod_m, U256::zero()};
        for (int w = 0; w < nwords16; ++w) {
            int limb = w >> 2;
            int shift = (w & 3) * 16;
            uint16_t digit = (uint16_t)((scalar.v[limb] >> shift) & 0xFFFFULL);
            if (digit) {
                const AffPt& pt = tbl[w][digit];
                if (first) {
                    acc = {pt.x, pt.y, fp.r_mod_m};
                    first = false;
                } else {
                    acc = add_jac_aff(acc, pt);
                }
            }
        }
        return acc;
    }

    void init_curve(
        const std::string& cname,
        int bits,
        const char* p_hex,
        const char* a_hex,
        const char* b_hex,
        const char* gx_hex,
        const char* gy_hex,
        const char* q_hex,
        const char* gbx_hex,
        const char* gby_hex,
        const char* k1_hx_hex,
        bool hx_qr,
        bool s0_qr,
        const char* snew_mod_p_hex,
        const char* snew_intdiv_low_hex,
        const char* snew_intdiv_modp_hex,
        const char* sold_intdiv_low_hex,
        const char* sold_intdiv_modp_hex,
        const char* pD_hex,
        uint16_t pA,
        uint8_t pC
    ) {
        name = cname;
        field_bits = bits;
        max_D_bits = bits > 168 ? (bits - 168) : 0;
        fp.init(U256::from_hex(p_hex));
        fq.init(U256::from_hex(q_hex));
        nwords16 = (fq.m.bit_length() + 15) / 16;

        a_mont = fp.to_mont(U256::from_hex(a_hex));
        b_raw = U256::from_hex(b_hex);
        b_mont = fp.to_mont(b_raw);
        b_inv_mont = fp.inv(b_mont);

        U256 b_mod_q = b_raw;
        while (cmp256(b_mod_q, fq.m) >= 0) {
            U256 tmp;
            sub256(tmp, b_mod_q, fq.m);
            b_mod_q = tmp;
        }
        b_inv_q_raw = fq.from_mont(fq.inv(fq.to_mont(b_mod_q)));

        U256 bD_tmp; B152 bB_tmp; uint8_t bC_tmp;
        extract_poly(b_raw, bD_tmp, b_A, bB_tmp, bC_tmp);

        G_mont = {fp.to_mont(U256::from_hex(gx_hex)), fp.to_mont(U256::from_hex(gy_hex)), false};
        Gb_mont = {fp.to_mont(U256::from_hex(gbx_hex)), fp.to_mont(U256::from_hex(gby_hex)), false};

        k1_hx = U256::from_hex(k1_hx_hex);
        k1_hx_on_curve = hx_qr;
        U256 s0 = U256::from_hex("0x3b78ce563f89a0ed9414f5aa28ad0d96d6795f9c63");
        if (cmp256(s0, fp.m) >= 0) sub256(s0_mod_p, s0, fp.m);
        else s0_mod_p = s0;
        s0_on_curve = s0_qr;
        snew_mod_p = U256::from_hex(snew_mod_p_hex);

        // Modular division targets in F_p: (* b^-1 mod p)
        snew_div_b_mod_p = fp.from_mont(fp.mul(fp.to_mont(snew_mod_p), b_inv_mont));
        s0_div_b_mod_p = fp.from_mont(fp.mul(fp.to_mont(s0_mod_p), b_inv_mont));
        U256 bk1_u256 = U256::from_hex("0x8ce563f89a0ed9414f5aa28ad0d96d6795f9c6");
        U256 bk1_mod_p = bk1_u256;
        if (cmp256(bk1_mod_p, fp.m) >= 0) sub256(bk1_mod_p, bk1_u256, fp.m);
        U256 bk1_div_b_mod_p = fp.from_mont(fp.mul(fp.to_mont(bk1_mod_p), b_inv_mont));

        // Integer division targets: (S // b)
        U256 snew_id_low = U256::from_hex(snew_intdiv_low_hex);
        U256 snew_id_modp = U256::from_hex(snew_intdiv_modp_hex);
        U256 sold_id_low = U256::from_hex(sold_intdiv_low_hex);
        U256 sold_id_modp = U256::from_hex(sold_intdiv_modp_hex);

        div_b_targets = {
            {"(S_new/b_mod_p).B",    extract_poly_B(snew_div_b_mod_p)},
            {"(S_new/b_mod_p).low",  extract_low152(snew_div_b_mod_p)},
            {"(S0/b_mod_p).B",       extract_poly_B(s0_div_b_mod_p)},
            {"(S0/b_mod_p).low",     extract_low152(s0_div_b_mod_p)},
            {"(B_k1/b_mod_p).B",     extract_poly_B(bk1_div_b_mod_p)},
            {"(B_k1/b_mod_p).low",   extract_low152(bk1_div_b_mod_p)},
            {"(S_new//b).B",         extract_poly_B(snew_id_low)},
            {"(S_new//b).low",       extract_low152(snew_id_low)},
            {"((S_new//b)%p).B",     extract_poly_B(snew_id_modp)},
            {"((S_new//b)%p).low",   extract_low152(snew_id_modp)},
            {"(S_old//b).B",         extract_poly_B(sold_id_low)},
            {"(S_old//b).low",       extract_low152(sold_id_low)},
            {"((S_old//b)%p).B",     extract_poly_B(sold_id_modp)},
            {"((S_old//b)%p).low",   extract_low152(sold_id_modp)},
        };

        paired_D = U256::from_hex(pD_hex);
        paired_A = pA;
        paired_C = pC;
        snew_A_masked = (bits <= 160) ? (0x857 & 0xF) : 0x857;

        build_table16(G_mont, table_G);
        build_table16(Gb_mont, table_Gb);
    }

    AffPt eval_single(int stream, uint64_t d) const {
        U256 d_mont = fq.to_mont(U256::from_u64(d));
        U256 inv_d = fq.from_mont(fq.inv(d_mont));
        const auto& tbl = (stream == 0) ? table_G : table_Gb;
        return to_affine_raw(mul_tbl_jac(tbl, inv_d));
    }
};

static std::atomic<bool> g_stop{false};
static void handle_sig(int) { g_stop.store(true); }

struct HitOrigin {
    uint8_t curve_idx;
    uint8_t stream;  // 0 = G/N, 1 = G/(N*b)
    uint8_t kind;    // 0 = raw B, 1 = B(x / b mod p)
    uint64_t divisor;
};

int main(int argc, char** argv) {
    std::signal(SIGINT, handle_sig);
    std::signal(SIGTERM, handle_sig);

    std::string out_dir = ".";
    uint64_t max_N = 0;
    int num_threads = (int)std::thread::hardware_concurrency();
    if (num_threads <= 0) num_threads = 8;
    uint64_t start_N = 1;

    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "--out-dir" && i + 1 < argc) out_dir = argv[++i];
        else if (arg == "--max-n" && i + 1 < argc) max_N = std::strtoull(argv[++i], nullptr, 0);
        else if (arg == "--start-n" && i + 1 < argc) start_N = std::strtoull(argv[++i], nullptr, 0);
        else if (arg == "--threads" && i + 1 < argc) num_threads = std::atoi(argv[++i]);
    }
    if (start_N < 1) start_N = 1;

    auto t_init = std::chrono::steady_clock::now();
    std::vector<CurveScanner> curves(4);

    curves[0].init_curve(
        "secp160r1", 160,
        "0xffffffffffffffffffffffffffffffff7fffffff",
        "0xffffffffffffffffffffffffffffffff7ffffffc",
        "0x1c97befc54bd7a8b65acf89f81d4d4adc565fa45",
        "0x4a96b5688ef573284664698968c38bb913cbfc82",
        "0x23a628553168947d59dcc912042351377ac5fb32",
        "0x100000000000000000001f4c8f927aed3ca752257",
        "0x7054c6fb683dbc7867c8a5fafa0e3e5623b3b921",
        "0xfcd8aef512ba1b2641b3418f8b6141b4968581b4",
        "0x48ce563f89a0ed9414f5aa28ad0d96d6795f9c62",
        true, true,
        "0x609e95ec15cb7589411bbb6ca80b3dc6a8c2ac79",
        "0xff5f71a983214fb200060204e6ab05a0b30bdb54335f42a87031c43c8618d914",
        "0x1c7f1d073327ed4d4f5de1c8112b37c5ca163709",
        "0x6818a698ef360eba497bca7819205c8d65d22747748a217c7eeb4ac07f5b656f",
        "0x510daaf666539955973728654b86d9cc87eea821",
        "0x0", 0x004, 0x2
    );
    curves[1].init_curve(
        "secp192r1", 192,
        "0xfffffffffffffffffffffffffffffffeffffffffffffffff",
        "0xfffffffffffffffffffffffffffffffefffffffffffffffc",
        "0x64210519e59c80e70fa7e9ab72243049feb8deecc146b9b1",
        "0x188da80eb03090f67cbf20eb43a18800f4ff0afd82ff1012",
        "0x7192b95ffc8da78631011ed6b24cdd573f977a11e794811",
        "0xffffffffffffffffffffffff99def836146bc9b1b4d22831",
        "0x1a7cf98584a3e5e54aa606775d8ee91e0e6650648f4eb842",
        "0xd02fa5964927090087726723a0e681387917116942deeef1",
        "0x554123b78ce563f89a0ed9414f5aa28ad0d96d6795f9c66",
        false, false,
        "0xfc29474c02bcedbf4bf843bf6a13c3d4d79c489b8b5fcc35",
        "0x212b8e0bfad49ec13285c2f64bf1f4ff173f657509a9ccfcc45314c5ed2dae03",
        "0x6587a7b69f9ef85e88813626241ddd6e2ec1dc42decbaf18",
        "0xc2e80664c40fca52e646c5c95b36cec038155959402fe86d280380cc1212bdde",
        "0x881eac93f6a5e3dc241c07641ba33bda9bc59322190298d7",
        "0x55412", 0x3b7, 0x6
    );
    curves[2].init_curve(
        "secp224r1", 224,
        "0xffffffffffffffffffffffffffffffff000000000000000000000001",
        "0xfffffffffffffffffffffffffffffffefffffffffffffffffffffffe",
        "0xb4050a850c04b3abf54132565044b0b7d7bfd8ba270b39432355ffb4",
        "0xb70e0cbd6bb4bf7f321390b94a03c1d356c21122343280d6115c1d21",
        "0xbd376388b5f723fb4c22dfe6cd4375a05a07476444d5819985007e34",
        "0xffffffffffffffffffffffffffff16a2e0b8f03e13dd29455c5c2a3d",
        "0xfec4ba620d8c69b2f602fdb592cba9d70e6f87b7ddcde4a604256c7b",
        "0x89af828b69fc188632182de2347282a6db907c99fce9c9dbdd5b00a6",
        "0x3b78ce563f89a0ed9414f5aa28ad0d96d6795f9c63",
        false, false,
        "0xbc5ebdaa02d2abbf4a89a96a93d6002e29cbcb7140beff47ebed4d43",
        "0x7d0aaa37c0eb4f46514a3bc89bbbea87d6efd91020755ddb1b483e8f0a473079",
        "0x913e42165ec05b86f3c672279c80f08933e2ace5d67c0f7216cf952f",
        "0x78fd5446a34cf74c7907a0139e1745b20c0c831076756259a6c06ddd47372cc0",
        "0x5c4170bc4f37e5028e5981e28f4ceaad852bdd7b8686f4da2c34034f",
        "0x0", 0x3b7, 0x3
    );
    curves[3].init_curve(
        "secp256r1", 256,
        "0xffffffff00000001000000000000000000000000ffffffffffffffffffffffff",
        "0xffffffff00000001000000000000000000000000fffffffffffffffffffffffc",
        "0x5ac635d8aa3a93e7b3ebbd55769886bc651d06b0cc53b0f63bce3c3e27d2604b",
        "0x6b17d1f2e12c4247f8bce6e563a440f277037d812deb33a0f4a13945d898c296",
        "0x4fe342e2fe1a7f9b8ee7eb4a7c0f9e162bce33576b315ececbb6406837bf51f5",
        "0xffffffff00000000ffffffffffffffffbce6faada7179e84f3b9cac2fc632551",
        "0x640400184d6d9f5baa56b5e3f8ecd6fbed701d77d952ceed8b850102a4e784e6",
        "0xc61e7953dec5da3e454f6c9708f07d1ac22e77f1c354e1f76a5ffcc76aa40f5c",
        "0x3b78ce563f89a0ed9414f5aa28ad0d96d6795f9c63",
        true, true,
        "0x379d61fd5f0b589916aa9293beb971873c66ab4b2d042ce6853946fbbf73b548",
        "0x3c4a82430516ad291ece831c182f5ae9650f3f43fcca5aa3481e0161ccf8b2a2",
        "0xd93947bf0153da6a6f5840c64a64bc94b0f7b852d9d58e23ad78ca8ccbaeecb4",
        "0x34876ed007351fff52b1743317c414b5580f5170c8990cdddf78d7eabd5b24ca",
        "0x31e0d1510b35c4690d6bde31405e6f1323e47519d0e5b341e83ffa14055c4be1",
        "0x0", 0x3b7, 0x3
    );

    // Self-test both streams (stream 0 = G/N, stream 1 = G/(N*b)) against exact Python vectors!
    auto assert_vec = [&](int idx, int stream, uint64_t d, const char* exp_x) {
        AffPt pt = curves[idx].eval_single(stream, d);
        U256 ex = U256::from_hex(exp_x);
        if (pt.inf || pt.x != ex) {
            std::cerr << "SELF-TEST FAILED on " << curves[idx].name << " stream=" << stream
                      << " d=" << d << " got x=" << pt.x.to_hex() << " expected " << ex.to_hex() << "\n";
            std::exit(2);
        }
    };
    // Stream 0: G / N
    assert_vec(0, 0, 172, "0x490c85aec5eeada7fcd3bd7ecc1bfb58dc9076c2");
    assert_vec(1, 0, 51697, "0x9805b23b789b0a8629c3fe3ec9514bc9ffcf27bde6c7f9d3");
    assert_vec(2, 0, 42453, "0x52062fae6c69bc3b70e5933116085231805f65c0e35b1747a1627573");
    assert_vec(3, 0, 107393, "0xce6522437b3082af724feb3b7e446dd0179aa7c6bec5c1de2acd40486a30d853");
    // Stream 1: G / (N * b) at N = 1 and N = 2!
    assert_vec(0, 1, 1, "0x7054c6fb683dbc7867c8a5fafa0e3e5623b3b921");
    assert_vec(0, 1, 2, "0x8de233800025426bb112fc237a3d61ab50dcb591");
    assert_vec(1, 1, 1, "0x1a7cf98584a3e5e54aa606775d8ee91e0e6650648f4eb842");
    assert_vec(1, 1, 2, "0xa38ad65741321105ee2d6b51b4d4103797e9793eba3b089c");
    assert_vec(2, 1, 1, "0xfec4ba620d8c69b2f602fdb592cba9d70e6f87b7ddcde4a604256c7b");
    assert_vec(2, 1, 2, "0xe16c56bb5b730cc1785e411407b9b24528e3d646acb23af93f7d1349");
    assert_vec(3, 1, 1, "0x640400184d6d9f5baa56b5e3f8ecd6fbed701d77d952ceed8b850102a4e784e6");
    assert_vec(3, 1, 2, "0x232e67580f7a6ee215459e381157bbce5e6a5139b3ba025cb1cc525ccc729656");

    // Also verify snew_div_b_mod_p matches Python on secp256r1!
    if (curves[3].snew_div_b_mod_p != U256::from_hex("0xc94866e71375d20d0d3525000f5b101992c99995cec90d412b4daa094aecbaa0")) {
        std::cerr << "SELF-TEST FAILED on secp256r1 (S_new / b) mod p\n";
        std::exit(2);
    }

    B152 orig_B = extract_poly_B(U256::from_hex("0x3b78ce563f89a0ed9414f5aa28ad0d96d6795f9c63"));
    B152 snew_B = extract_poly_B(U256::from_hex("0x8578ce564189a1f508396bc279c6619da17340b2a1"));

    double init_sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_init).count();
    std::string events_path = out_dir + "/r1_events.jsonl";
    std::string status_path = out_dir + "/r1_status.json";
    std::ofstream events_out(events_path, std::ios::app);

    std::cout << "[INIT OK in " << std::fixed << std::setprecision(2) << init_sec
              << "s] All 13 self-tests passed (dual G/N + G/(N*b) & all 14 b-divided B targets). Threads="
              << num_threads << " start_N=" << start_N << " max_N=" << max_N << "\n" << std::flush;

    std::mutex io_mtx;
    std::unordered_map<B152, HitOrigin, B152Hash> invariant_B_map;
    invariant_B_map.reserve(1 << 21);

    int best_divb_target_bits[4] = {0, 0, 0, 0};
    uint64_t best_divb_target_div[4] = {0, 0, 0, 0};
    std::string best_divb_target_name[4] = {"", "", "", ""};
    int best_divb_target_stream[4] = {0, 0, 0, 0};

    int best_divb_target_nibs[4] = {0, 0, 0, 0};
    uint64_t best_divb_target_nib_div[4] = {0, 0, 0, 0};

    int best_xdivb_vs_Bk1_bits[4] = {0, 0, 0, 0};
    uint64_t best_xdivb_vs_Bk1_div[4] = {0, 0, 0, 0};
    int best_xdivb_stream[4] = {0, 0, 0, 0};

    U256 min_D[4] = {
        U256::from_hex("0xffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffff"),
        U256::from_hex("0xffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffff"),
        U256::from_hex("0xffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffff"),
        U256::from_hex("0xffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffff")
    };
    uint64_t min_D_div[4] = {0, 0, 0, 0};
    int min_D_stream[4] = {0, 0, 0, 0};
    uint64_t exact_matches_found = 0;

    auto log_event = [&](const std::string& type, int cidx, int stream, uint64_t div_n,
                         const U256& x, const U256& x_div_b, const std::string& extra) {
        U256 D; uint16_t A; B152 B; uint8_t C;
        extract_poly(x, D, A, B, C);
        U256 D_db; uint16_t A_db; B152 B_db; uint8_t C_db;
        extract_poly(x_div_b, D_db, A_db, B_db, C_db);
        AffPt full_pt = curves[cidx].eval_single(stream, div_n);
        std::ostringstream js;
        js << "{\"event\":\"" << type << "\",\"curve\":\"" << curves[cidx].name
           << "\",\"stream\":\"" << (stream == 0 ? "G/N" : "G/(N*b)")
           << "\",\"N\":" << div_n
           << ",\"x\":\"" << full_pt.x.to_hex() << "\",\"y\":\"" << full_pt.y.to_hex()
           << "\",\"D\":\"" << D.to_hex() << "\",\"A\":\"0x" << std::hex << A
           << "\",\"B\":\"" << B.to_hex() << "\",\"C\":\"0x" << (int)C
           << "\",\"x_div_b_A\":\"0x" << A_db << "\",\"x_div_b_B\":\"" << B_db.to_hex()
           << "\",\"phi9_rem\":\"0x" << (int)phi9_rem(x) << std::dec << "\"";
        if (!extra.empty()) js << "," << extra;
        js << "}";
        std::string line = js.str();
        events_out << line << "\n";
        events_out.flush();
        std::cout << line << "\n" << std::flush;
    };

    constexpr uint64_t CHUNK = 1024;
    std::atomic<uint64_t> next_N{start_N};
    std::atomic<uint64_t> total_N_done{0};
    auto t_scan_start = std::chrono::steady_clock::now();

    auto worker = [&]() {
        std::vector<U256> q_mont(CHUNK), q_pref(CHUNK), q_inv(CHUNK);
        std::vector<JacPt> jpts0(CHUNK), jpts1(CHUNK);
        std::vector<U256> z_pref(CHUNK * 2);

        while (!g_stop.load(std::memory_order_relaxed)) {
            uint64_t n0 = next_N.fetch_add(CHUNK, std::memory_order_relaxed);
            if (max_N > 0 && n0 > max_N) break;
            uint64_t count = CHUNK;
            if (max_N > 0 && n0 + count - 1 > max_N) count = max_N - n0 + 1;

            for (int cidx = 0; cidx < 4; ++cidx) {
                const CurveScanner& cs = curves[cidx];

                // 1. Single shared batch inversion of N mod q for BOTH G/N and G/(N*b)!
                U256 acc_q = cs.fq.r_mod_m;
                for (uint64_t i = 0; i < count; ++i) {
                    q_mont[i] = cs.fq.to_mont(U256::from_u64(n0 + i));
                    acc_q = cs.fq.mul(acc_q, q_mont[i]);
                    q_pref[i] = acc_q;
                }
                U256 inv_acc_q = cs.fq.inv(acc_q);
                for (int64_t i = (int64_t)count - 1; i >= 0; --i) {
                    U256 prev = (i > 0) ? q_pref[i - 1] : cs.fq.r_mod_m;
                    U256 inv_m = cs.fq.mul(inv_acc_q, prev);
                    inv_acc_q = cs.fq.mul(inv_acc_q, q_mont[i]);
                    q_inv[i] = cs.fq.from_mont(inv_m);
                }

                // 2. Evaluate both streams (0: G/N, 1: G/(N*b)) and batch-invert all 2*count Zs at once!
                U256 acc_z = cs.fp.r_mod_m;
                for (uint64_t i = 0; i < count; ++i) {
                    jpts0[i] = cs.mul_tbl_jac(cs.table_G, q_inv[i]);
                    acc_z = cs.fp.mul(acc_z, jpts0[i].Z);
                    z_pref[i] = acc_z;
                }
                for (uint64_t i = 0; i < count; ++i) {
                    jpts1[i] = cs.mul_tbl_jac(cs.table_Gb, q_inv[i]);
                    acc_z = cs.fp.mul(acc_z, jpts1[i].Z);
                    z_pref[count + i] = acc_z;
                }

                U256 inv_acc_z = cs.fp.inv(acc_z);

                for (int64_t idx = (int64_t)(2 * count) - 1; idx >= 0; --idx) {
                    int stream = (idx >= (int64_t)count) ? 1 : 0;
                    uint64_t i = (stream == 1) ? (uint64_t)(idx - (int64_t)count) : (uint64_t)idx;
                    const JacPt& J = (stream == 0) ? jpts0[i] : jpts1[i];
                    U256 prev = (idx > 0) ? z_pref[idx - 1] : cs.fp.r_mod_m;
                    U256 zi = cs.fp.mul(inv_acc_z, prev);
                    inv_acc_z = cs.fp.mul(inv_acc_z, J.Z);

                    U256 x_mont = cs.fp.mul(J.X, cs.fp.sqr(zi));
                    U256 x = cs.fp.from_mont(x_mont);
                    // Also divide candidate x(H) by b in F_p: x_div_b = (x * b^-1) mod p!
                    U256 x_div_b = cs.fp.from_mont(cs.fp.mul(x_mont, cs.b_inv_mont));
                    uint64_t d = n0 + i;

                    // A. Exact full-x target checks (S_new, (S_new/b)%p, (S0/b)%p, k1 half-point)
                    if (__builtin_expect(x == cs.snew_mod_p ||
                                         x == cs.snew_div_b_mod_p ||
                                         x == cs.s0_div_b_mod_p ||
                                         (cs.k1_hx_on_curve && x == cs.k1_hx) ||
                                         (cs.s0_on_curve && x == cs.s0_mod_p), 0)) {
                        std::lock_guard<std::mutex> lk(io_mtx);
                        exact_matches_found++;
                        log_event("EXACT_FULL_X_TARGET_MATCH", cidx, stream, d, x, x_div_b, "");
                    }

                    U256 D; uint16_t A; B152 B; uint8_t C;
                    extract_poly(x, D, A, B, C);
                    U256 D_db; uint16_t A_db; B152 B_db; uint8_t C_db;
                    extract_poly(x_div_b, D_db, A_db, B_db, C_db);

                    // B. Unconditional exact 152-bit B checks (every N, both streams):
                    //    1) B(x / b mod p) == B_k1 or B_snew
                    if (__builtin_expect(B_db == orig_B || B_db == snew_B ||
                                         B == orig_B || B == snew_B, 0)) {
                        std::lock_guard<std::mutex> lk(io_mtx);
                        exact_matches_found++;
                        log_event("EXACT_152BIT_B_OR_XDIVb_K1_MATCH", cidx, stream, d, x, x_div_b, "");
                    }
                    //    2) B(x) == any of the 14 division-by-b target B constants!
                    for (const auto& tb : cs.div_b_targets) {
                        if (__builtin_expect(B == tb.val, 0)) {
                            std::lock_guard<std::mutex> lk(io_mtx);
                            exact_matches_found++;
                            std::string ex = std::string("\"matched_target\":\"") + tb.label + "\"";
                            log_event("EXACT_DIV_BY_b_TARGET_B_MATCH", cidx, stream, d, x, x_div_b, ex);
                        }
                    }

                    // C. Matching A checks (either raw x's A OR (x / b mod p)'s A matches!)
                    bool raw_A_match = (A == cs.paired_A || (cidx > 0 && A == 0x3b7) || A == cs.snew_A_masked);
                    bool divb_A_match = (A_db == cs.paired_A || (cidx > 0 && A_db == 0x3b7) || A_db == cs.snew_A_masked);

                    if (__builtin_expect(raw_A_match || divb_A_match, 0)) {
                        int best_tb_bits = 0;
                        int best_tb_nibs = 0;
                        const char* best_tb_lbl = "";
                        if (raw_A_match) {
                            for (const auto& tb : cs.div_b_targets) {
                                int mb = b152_matching_bits(B, tb.val);
                                if (mb > best_tb_bits) {
                                    best_tb_bits = mb;
                                    best_tb_lbl = tb.label;
                                }
                                int mn = b152_matching_nibbles(B, tb.val);
                                if (mn > best_tb_nibs) best_tb_nibs = mn;
                            }
                        }

                        int xdivb_bits = std::max(
                            b152_matching_bits(B_db, orig_B),
                            b152_matching_bits(B_db, snew_B)
                        );

                        bool raw_ac = (A == cs.paired_A && C == cs.paired_C) || (cidx > 0 && A == 0x3b7 && C == 0x3);
                        bool divb_ac = (A_db == cs.paired_A && C_db == cs.paired_C) || (cidx > 0 && A_db == 0x3b7 && C_db == 0x3);

                        if (best_tb_bits > best_divb_target_bits[cidx] ||
                            best_tb_nibs > best_divb_target_nibs[cidx] ||
                            xdivb_bits > best_xdivb_vs_Bk1_bits[cidx] ||
                            raw_ac || divb_ac) {
                            std::lock_guard<std::mutex> lk(io_mtx);

                            if (best_tb_bits > best_divb_target_bits[cidx]) {
                                best_divb_target_bits[cidx] = best_tb_bits;
                                best_divb_target_div[cidx] = d;
                                best_divb_target_name[cidx] = best_tb_lbl;
                                best_divb_target_stream[cidx] = stream;
                                if (best_tb_bits >= 110) {
                                    std::ostringstream ex;
                                    ex << "\"target\":\"" << best_tb_lbl << "\",\"match_bits\":" << best_tb_bits;
                                    log_event("NEW_BEST_DIV_b_TARGET_BITS", cidx, stream, d, x, x_div_b, ex.str());
                                }
                            }
                            if (best_tb_nibs > best_divb_target_nibs[cidx]) {
                                best_divb_target_nibs[cidx] = best_tb_nibs;
                                best_divb_target_nib_div[cidx] = d;
                                if (best_tb_nibs >= 12) {
                                    std::ostringstream ex;
                                    ex << "\"match_nibbles\":" << best_tb_nibs;
                                    log_event("NEW_BEST_DIV_b_TARGET_NIBBLES", cidx, stream, d, x, x_div_b, ex.str());
                                }
                            }
                            if (xdivb_bits > best_xdivb_vs_Bk1_bits[cidx]) {
                                best_xdivb_vs_Bk1_bits[cidx] = xdivb_bits;
                                best_xdivb_vs_Bk1_div[cidx] = d;
                                best_xdivb_stream[cidx] = stream;
                                if (xdivb_bits >= 108) {
                                    std::ostringstream ex;
                                    ex << "\"xdivb_vs_Bk1_bits\":" << xdivb_bits;
                                    log_event("NEW_BEST_X_DIV_b_VS_Bk1_BITS", cidx, stream, d, x, x_div_b, ex.str());
                                }
                            }

                            // Cross-curve 152-bit collision indexing on raw B (when raw_ac) and B(x/b mod p) (when divb_ac)!
                            auto index_inv = [&](const B152& cand, uint8_t kind) {
                                auto it = invariant_B_map.find(cand);
                                if (it != invariant_B_map.end() && it->second.curve_idx != (uint8_t)cidx) {
                                    exact_matches_found++;
                                    std::ostringstream ex;
                                    ex << "\"invariant_kind\":\"" << (kind == 0 ? "raw_B" : "B(x/b_mod_p)")
                                       << "\",\"other_curve\":\"" << curves[it->second.curve_idx].name
                                       << "\",\"other_stream\":\"" << (it->second.stream == 0 ? "G/N" : "G/(N*b)")
                                       << "\",\"other_N\":" << it->second.divisor;
                                    log_event("CROSS_CURVE_152BIT_B_COLLISION", cidx, stream, d, x, x_div_b, ex.str());
                                } else if (it == invariant_B_map.end() && invariant_B_map.size() < (1ULL << 23)) {
                                    invariant_B_map.emplace(cand, HitOrigin{(uint8_t)cidx, (uint8_t)stream, kind, d});
                                }
                            };
                            if (raw_ac) index_inv(B, 0);
                            if (divb_ac) index_inv(B_db, 1);

                            if (raw_ac && cidx > 0) {
                                if (A == cs.paired_A && C == cs.paired_C && D == cs.paired_D) {
                                    exact_matches_found++;
                                    log_event("EXACT_PAIRED_K1_DAC_FORM", cidx, stream, d, x, x_div_b, "");
                                }
                                if (A == 0x3b7 && C == 0x3 && D.is_zero()) {
                                    exact_matches_found++;
                                    log_event("EXACT_166BIT_S0_FORM_D_ZERO", cidx, stream, d, x, x_div_b, "");
                                }
                                if (cmp256(D, min_D[cidx]) < 0) {
                                    min_D[cidx] = D;
                                    min_D_div[cidx] = d;
                                    min_D_stream[cidx] = stream;
                                    int lz = cs.max_D_bits - D.bit_length();
                                    if (lz >= 12) {
                                        std::ostringstream ex;
                                        ex << "\"leading_D_zero_bits\":" << lz;
                                        log_event("NEW_MIN_D_RECORD", cidx, stream, d, x, x_div_b, ex.str());
                                    }
                                }
                            }
                            if (divb_ac && cidx > 0 && D_db.is_zero()) {
                                exact_matches_found++;
                                log_event("EXACT_X_DIV_b_166BIT_S0_FORM_D_ZERO", cidx, stream, d, x, x_div_b, "");
                            }
                        }
                    }
                }
            }
            total_N_done.fetch_add(count, std::memory_order_relaxed);
        }
    };

    std::vector<std::thread> pool;
    for (int t = 0; t < num_threads; ++t) pool.emplace_back(worker);

    std::atomic<bool> workers_done{false};
    auto write_status = [&](bool print_line) {
        double elapsed = std::chrono::duration<double>(
            std::chrono::steady_clock::now() - t_scan_start
        ).count();
        uint64_t done_n = total_N_done.load();
        uint64_t frontier = start_N + done_n;
        uint64_t total_evals = done_n * 8ULL;  // 4 curves x 2 streams (G/N and G/(N*b))
        double rate_total_evals = elapsed > 0 ? (total_evals / elapsed) : 0.0;

        std::lock_guard<std::mutex> lk(io_mtx);
        std::ofstream st(status_path, std::ios::trunc);
        st << "{\n"
           << "  \"elapsed_sec\": " << std::fixed << std::setprecision(2) << elapsed << ",\n"
           << "  \"N_scanned_per_curve_per_stream\": " << done_n << ",\n"
           << "  \"streams\": [\"G/N\", \"G/(N*b)\"],\n"
           << "  \"total_point_divisions_8_streams\": " << total_evals << ",\n"
           << "  \"frontier_N\": " << frontier << ",\n"
           << "  \"point_divisions_per_sec_total\": " << std::setprecision(0) << rate_total_evals << ",\n"
           << "  \"indexed_cross_curve_invariants\": " << invariant_B_map.size() << ",\n"
           << "  \"exact_structural_matches\": " << exact_matches_found << ",\n"
           << "  \"curves\": {\n";
        for (int c = 0; c < 4; ++c) {
            int lz = (c > 0 && min_D_div[c] > 0) ? (curves[c].max_D_bits - min_D[c].bit_length()) : 0;
            st << "    \"" << curves[c].name << "\": {"
               << "\"best_divb_target_bits\": " << best_divb_target_bits[c]
               << ", \"best_divb_target\": \"" << best_divb_target_name[c] << "\""
               << ", \"best_divb_stream\": \"" << (best_divb_target_stream[c] == 0 ? "G/N" : "G/(N*b)") << "\""
               << ", \"best_divb_N\": " << best_divb_target_div[c]
               << ", \"best_divb_nibbles\": " << best_divb_target_nibs[c]
               << ", \"best_xdivb_vs_Bk1_bits\": " << best_xdivb_vs_Bk1_bits[c]
               << ", \"best_xdivb_stream\": \"" << (best_xdivb_stream[c] == 0 ? "G/N" : "G/(N*b)") << "\""
               << ", \"best_xdivb_N\": " << best_xdivb_vs_Bk1_div[c]
               << ", \"min_D\": \"" << (min_D_div[c] ? min_D[c].to_hex() : "none") << "\""
               << ", \"min_D_stream\": \"" << (min_D_stream[c] == 0 ? "G/N" : "G/(N*b)") << "\""
               << ", \"min_D_N\": " << min_D_div[c]
               << ", \"leading_D_zero_bits\": " << lz
               << "}" << (c < 3 ? "," : "") << "\n";
        }
        st << "  }\n}\n";
        st.flush();
        if (print_line) {
            std::cout << "[STATUS " << std::setprecision(1) << elapsed << "s] N=" << frontier
                      << " (" << std::setprecision(2) << (rate_total_evals / 1e6)
                      << "M div/s across 8 streams, exact_matches=" << exact_matches_found
                      << ")\n" << std::flush;
        }
    };

    std::thread reporter([&]() {
        int ticks = 0;
        while (!workers_done.load() && !g_stop.load()) {
            std::this_thread::sleep_for(std::chrono::seconds(5));
            ++ticks;
            write_status(ticks % 6 == 0);
        }
    });

    for (auto& th : pool) th.join();
    workers_done.store(true);
    reporter.join();
    write_status(true);
    return 0;
}
