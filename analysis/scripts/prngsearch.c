// Exhaustive 32-bit-seed search: does any common 1999-era PRNG emit the shared
// 18-byte core of the SEC 2 k1 half-points within its first 96 output bytes?
#include <stdio.h>
#include <stdint.h>
#include <string.h>
#include <stdlib.h>

static const uint8_t NEEDLE_F[18] = {0xce,0x56,0x3f,0x89,0xa0,0xed,0x94,0x14,0xf5,0xaa,
                                     0x28,0xad,0x0d,0x96,0xd6,0x79,0x5f,0x9c};
static uint8_t NEEDLE_R[18];
#define STREAM 48

static inline int scan(const uint8_t *s, int n, uint32_t seed, const char *tag) {
    int hit = 0;
    for (int i = 0; i + 18 <= n; i++) {
        if (s[i]==NEEDLE_F[0] && !memcmp(s+i, NEEDLE_F, 18)) {
            printf("HIT %s seed=%u (0x%08x) offset=%d order=forward\n", tag, seed, seed, i); hit=1; }
        if (s[i]==NEEDLE_R[0] && !memcmp(s+i, NEEDLE_R, 18)) {
            printf("HIT %s seed=%u (0x%08x) offset=%d order=reversed\n", tag, seed, seed, i); hit=1; }
    }
    return hit;
}

// ---- 15-bit LCG family: out = (s >> 16) & 0x7fff ----
static void run_lcg15(uint32_t a, uint32_t c, const char *name) {
    uint8_t lo[STREAM], hi[STREAM];
    char t1[64], t2[64];
    snprintf(t1, 64, "%s/lowbyte", name); snprintf(t2, 64, "%s/highbyte", name);
    for (uint64_t seed = 0; seed < (1ULL<<32); seed++) {
        if ((seed & 0x0fffffffULL) == 0 && seed) fprintf(stderr, "progress %.0f%%\n", 100.0*seed/4294967296.0);
        uint32_t s = (uint32_t)seed;
        for (int i = 0; i < STREAM; i++) {
            s = a*s + c;
            uint32_t o = (s >> 16) & 0x7fff;
            lo[i] = o & 0xff; hi[i] = (o >> 7) & 0xff;
        }
        scan(lo, STREAM, (uint32_t)seed, t1);
    }
}
// ---- 32-bit LCG (Numerical Recipes): out = s ----
static void run_nr(void) {
    uint8_t be[STREAM], le[STREAM];
    for (uint64_t seed = 0; seed < (1ULL<<32); seed++) {
        if ((seed & 0x0fffffffULL) == 0 && seed) fprintf(stderr, "progress %.0f%%\n", 100.0*seed/4294967296.0);
        uint32_t s = (uint32_t)seed;
        for (int i = 0; i < STREAM/4; i++) {
            s = 1664525u*s + 1013904223u;
            be[4*i]=s>>24; be[4*i+1]=s>>16; be[4*i+2]=s>>8; be[4*i+3]=s;
            le[4*i]=s; le[4*i+1]=s>>8; le[4*i+2]=s>>16; le[4*i+3]=s>>24;
        }
        scan(be, STREAM, (uint32_t)seed, "NR32/BE");
        scan(le, STREAM, (uint32_t)seed, "NR32/LE");
    }
}
// ---- Park-Miller: s = 16807 s mod (2^31-1) ----
static void run_pm(void) {
    uint8_t be[STREAM], le[STREAM];
    for (uint64_t seed = 1; seed < 2147483647ULL; seed++) {
        if ((seed & 0x0fffffffULL) == 0) fprintf(stderr, "progress %.0f%%\n", 100.0*seed/2147483647.0);
        uint64_t s = seed;
        for (int i = 0; i < STREAM/4; i++) {
            s = (16807ULL * s) % 2147483647ULL;
            uint32_t o = (uint32_t)s;
            be[4*i]=o>>24; be[4*i+1]=o>>16; be[4*i+2]=o>>8; be[4*i+3]=o;
            le[4*i]=o; le[4*i+1]=o>>8; le[4*i+2]=o>>16; le[4*i+3]=o>>24;
        }
        scan(be, STREAM, (uint32_t)seed, "ParkMiller/BE");
        scan(le, STREAM, (uint32_t)seed, "ParkMiller/LE");
    }
}
// ---- MT19937, 1998 sgenrand seeding (pure LCG: closed form for mt[i]) ----
#define MT_N 624
#define MT_M 397
#define UPPER 0x80000000u
#define LOWER 0x7fffffffu
#define MATRIX_A 0x9908b0dfu
static inline uint32_t temper(uint32_t y){
    y ^= (y >> 11); y ^= (y << 7) & 0x9d2c5680u; y ^= (y << 15) & 0xefc60000u; y ^= (y >> 18); return y; }
static void run_mt1998(void) {
    const int K = STREAM/4;                // outputs needed
    uint32_t pw[MT_M + K + 2];             // 69069^i mod 2^32
    pw[0] = 1; for (int i = 1; i < MT_M+K+2; i++) pw[i] = pw[i-1]*69069u;
    uint8_t be[STREAM], le[STREAM];
    for (uint64_t seed = 0; seed < (1ULL<<32); seed++) {
        if ((seed & 0x0fffffffULL) == 0 && seed) fprintf(stderr, "progress %.0f%%\n", 100.0*seed/4294967296.0);
        uint32_t s = (uint32_t)seed;
        uint32_t newmt[K+1];
        for (int k = 0; k < K; k++) {
            uint32_t mk = pw[k]*s, mk1 = pw[k+1]*s, mkM = pw[k+MT_M]*s;
            uint32_t y = (mk & UPPER) | (mk1 & LOWER);
            uint32_t v = mkM ^ (y >> 1) ^ ((y & 1u) ? MATRIX_A : 0u);
            newmt[k] = v;
            uint32_t o = temper(v);
            be[4*k]=o>>24; be[4*k+1]=o>>16; be[4*k+2]=o>>8; be[4*k+3]=o;
            le[4*k]=o; le[4*k+1]=o>>8; le[4*k+2]=o>>16; le[4*k+3]=o>>24;
        }
        scan(be, STREAM, (uint32_t)seed, "MT19937-1998/BE");
        scan(le, STREAM, (uint32_t)seed, "MT19937-1998/LE");
    }
}
// ---- MT19937, 2002 init_genrand seeding (sequential, ~400 ops/seed) ----
static void run_mt2002(void) {
    const int K = STREAM/4;
    uint8_t be[STREAM], le[STREAM];
    uint32_t mt[MT_M + K + 2];
    for (uint64_t seed = 0; seed < (1ULL<<32); seed++) {
        if ((seed & 0x0fffffffULL) == 0 && seed) fprintf(stderr, "progress %.0f%%\n", 100.0*seed/4294967296.0);
        mt[0] = (uint32_t)seed;
        for (int i = 1; i < MT_M+K+1; i++)
            mt[i] = 1812433253u * (mt[i-1] ^ (mt[i-1] >> 30)) + (uint32_t)i;
        for (int k = 0; k < K; k++) {
            uint32_t y = (mt[k] & UPPER) | (mt[k+1] & LOWER);
            uint32_t v = mt[k+MT_M] ^ (y >> 1) ^ ((y & 1u) ? MATRIX_A : 0u);
            uint32_t o = temper(v);
            be[4*k]=o>>24; be[4*k+1]=o>>16; be[4*k+2]=o>>8; be[4*k+3]=o;
            le[4*k]=o; le[4*k+1]=o>>8; le[4*k+2]=o>>16; le[4*k+3]=o>>24;
        }
        scan(be, STREAM, (uint32_t)seed, "MT19937-2002/BE");
        scan(le, STREAM, (uint32_t)seed, "MT19937-2002/LE");
    }
}
// ---- glibc random() TYPE_3 ----
static void run_glibc(void) {
    const int K = STREAM/4;
    uint8_t be[STREAM], le[STREAM], lb[STREAM];
    int32_t r[344 + K + 4];
    for (uint64_t seed = 0; seed < (1ULL<<32); seed++) {
        if ((seed & 0x0fffffffULL) == 0 && seed) fprintf(stderr, "progress %.0f%%\n", 100.0*seed/4294967296.0);
        uint32_t sd = (uint32_t)seed; if (sd == 0) sd = 1;
        r[0] = (int32_t)sd;
        for (int i = 1; i < 31; i++) {
            int64_t hi = r[i-1] / 127773, lo = r[i-1] % 127773;
            int64_t w = 16807*lo - 2836*hi; if (w < 0) w += 2147483647;
            r[i] = (int32_t)w;
        }
        for (int i = 31; i < 34; i++) r[i] = r[i-31];
        for (int i = 34; i < 344 + K; i++) r[i] = (int32_t)((uint32_t)r[i-31] + (uint32_t)r[i-3]);
        for (int k = 0; k < K; k++) {
            uint32_t o = ((uint32_t)r[344+k]) >> 1;
            be[4*k]=o>>24; be[4*k+1]=o>>16; be[4*k+2]=o>>8; be[4*k+3]=o;
            le[4*k]=o; le[4*k+1]=o>>8; le[4*k+2]=o>>16; le[4*k+3]=o>>24;
            lb[k] = o & 0xff;
        }
        scan(be, STREAM, (uint32_t)seed, "glibc/BE");
        scan(le, STREAM, (uint32_t)seed, "glibc/LE");
        scan(lb, K, (uint32_t)seed, "glibc/lowbyte");
    }
}


// ---- drand48/lrand48: 48-bit LCG, srand48(seed) -> state = (seed<<16)|0x330E; lrand48 = state>>17 (31 bits) ----
static void run_drand48(void) {
    uint8_t be[STREAM], le[STREAM];
    const uint64_t A = 0x5DEECE66DULL, C = 0xBULL, MASK = (1ULL<<48)-1;
    for (uint64_t seed = 0; seed < (1ULL<<32); seed++) {
        if ((seed & 0x0fffffffULL) == 0 && seed) fprintf(stderr, "progress %.0f%%\n", 100.0*seed/4294967296.0);
        uint64_t s = ((seed & 0xffffffffULL) << 16) | 0x330EULL;
        for (int i = 0; i < STREAM/4; i++) {
            s = (A*s + C) & MASK;
            uint32_t o = (uint32_t)(s >> 17);
            be[4*i]=o>>24; be[4*i+1]=o>>16; be[4*i+2]=o>>8; be[4*i+3]=o;
            le[4*i]=o; le[4*i+1]=o>>8; le[4*i+2]=o>>16; le[4*i+3]=o>>24;
        }
        scan(be, STREAM, (uint32_t)seed, "drand48/BE");
        scan(le, STREAM, (uint32_t)seed, "drand48/LE");
    }
}
// ---- BSD 4.3 rand(): same LCG as ANSI but returns the 31-bit state ----
static void run_bsd(void) {
    uint8_t be[STREAM], le[STREAM];
    for (uint64_t seed = 0; seed < (1ULL<<32); seed++) {
        if ((seed & 0x0fffffffULL) == 0 && seed) fprintf(stderr, "progress %.0f%%\n", 100.0*seed/4294967296.0);
        uint32_t s = (uint32_t)seed;
        for (int i = 0; i < STREAM/4; i++) {
            s = 1103515245u*s + 12345u;
            uint32_t o = s & 0x7fffffffu;
            be[4*i]=o>>24; be[4*i+1]=o>>16; be[4*i+2]=o>>8; be[4*i+3]=o;
            le[4*i]=o; le[4*i+1]=o>>8; le[4*i+2]=o>>16; le[4*i+3]=o>>24;
        }
        scan(be, STREAM, (uint32_t)seed, "BSD43/BE");
        scan(le, STREAM, (uint32_t)seed, "BSD43/LE");
    }
}
// ---- Wichmann-Hill (Python 1.x whrandom): seeds x,y,z in 1..255 ----
static void run_wh(void) {
    uint8_t out[STREAM];
    for (int x0 = 1; x0 < 256; x0++) for (int y0 = 1; y0 < 256; y0++) for (int z0 = 1; z0 < 256; z0++) {
        int x = x0, y = y0, z = z0;
        for (int i = 0; i < STREAM; i++) {
            x = (171*x) % 30269; y = (172*y) % 30307; z = (170*z) % 30323;
            double r = x/30269.0 + y/30307.0 + z/30323.0; r -= (int)r;
            out[i] = (uint8_t)(r*256.0);
        }
        scan(out, STREAM, (uint32_t)((x0<<16)|(y0<<8)|z0), "WichmannHill");
    }
}

int main(int argc, char **argv) {
    for (int i = 0; i < 18; i++) NEEDLE_R[i] = NEEDLE_F[17-i];
    if (argc < 2) { fprintf(stderr, "usage: %s <msvc|ansi|borland|nr|pm|mt1998|mt2002|glibc>\n", argv[0]); return 1; }
    const char *w = argv[1];
    if (!strcmp(w,"msvc"))    run_lcg15(214013u, 2531011u, "MSVC");
    else if (!strcmp(w,"ansi"))    run_lcg15(1103515245u, 12345u, "ANSI-C");
    else if (!strcmp(w,"borland")) run_lcg15(22695477u, 1u, "Borland");
    else if (!strcmp(w,"nr"))      run_nr();
    else if (!strcmp(w,"pm"))      run_pm();
    else if (!strcmp(w,"mt1998"))  run_mt1998();
    else if (!strcmp(w,"mt2002"))  run_mt2002();
    else if (!strcmp(w,"glibc"))   run_glibc();
    else if (!strcmp(w,"drand48")) run_drand48();
    else if (!strcmp(w,"bsd"))     run_bsd();
    else if (!strcmp(w,"wh"))      run_wh();
    else { fprintf(stderr, "unknown\n"); return 1; }
    printf("DONE %s\n", w);
    return 0;
}
