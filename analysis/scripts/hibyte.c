// Inversion search for 15-bit-output LCGs under byte = out >> 7.
// For needle byte n0, outputs o0 in {n0<<7 | low7}; states s with (s>>16)&0x7fff == o0: 2^17 each.
#include <stdio.h>
#include <stdint.h>
#include <string.h>
static const uint8_t NF[18] = {0xce,0x56,0x3f,0x89,0xa0,0xed,0x94,0x14,0xf5,0xaa,0x28,0xad,0x0d,0x96,0xd6,0x79,0x5f,0x9c};
static void run(uint32_t a, uint32_t c, const char *name, const uint8_t *N) {
    for (uint32_t o0 = (uint32_t)N[0] << 7; o0 < ((uint32_t)N[0] << 7) + 128; o0++) {
        for (uint32_t hi = 0; hi < 2; hi++) for (uint32_t lo = 0; lo < 65536; lo++) {
            uint32_t s = (hi << 31) | (o0 << 16) | lo;   // state AFTER producing o0
            uint32_t t = s; int ok = 1;
            for (int i = 1; i < 18; i++) {
                t = a*t + c;
                if ((((t >> 16) & 0x7fff) >> 7) != N[i]) { ok = 0; break; }
            }
            if (ok) {
                // recover seed: invert one step from s
                printf("HIT %s state_after_first=0x%08x\n", name, s);
            }
        }
    }
}
int main(void) {
    uint8_t NR[18]; for (int i = 0; i < 18; i++) NR[i] = NF[17-i];
    run(214013u, 2531011u, "MSVC>>7/fwd", NF);      run(214013u, 2531011u, "MSVC>>7/rev", NR);
    run(1103515245u, 12345u, "ANSI>>7/fwd", NF);    run(1103515245u, 12345u, "ANSI>>7/rev", NR);
    run(22695477u, 1u, "Borland>>7/fwd", NF);       run(22695477u, 1u, "Borland>>7/rev", NR);
    printf("DONE hibyte\n"); return 0;
}
