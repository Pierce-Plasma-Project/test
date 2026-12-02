// The Wieferich pipeline just above 2^64 (single CPU thread).
// n in [2^64, 2^65): n needs 65 bits, n^2 needs up to 130 bits -> 3-limb (192-bit) Montgomery arithmetic mod n^2,
// division-free start: x = 2^(192-c) is the Montgomery image of 2^-c, then square / halve; 2^(-(n-1)/2) == +-1 <=> Wieferich.
// Window: odd n in [2^64, 2^64 + 2^31).  Sieve depths 2^10 .. 2^32 (2^32 is just short of sqrt: complete up to a handful of semiprimes).
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
typedef uint64_t u64; typedef unsigned __int128 u128;
static double now(){ struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }
typedef struct { u64 N[3]; u64 ninv; } mod_t;
static inline int geq(const u64 *a, const u64 *b){ for (int i = 2; i >= 0; i--) if (a[i] != b[i]) return a[i] > b[i]; return 1; }
static inline void sub3(u64 *a, const u64 *b){ u128 br = 0; for (int i = 0; i < 3; i++) { u128 d = (u128)a[i] - b[i] - br; a[i] = (u64)d; br = (d >> 64) & 1; } }
static inline void mmul(const u64 *a, const u64 *b, u64 *r, const mod_t *M){ u64 t[5] = {0};
    for (int i = 0; i < 3; i++) { u128 c = 0;
        for (int j = 0; j < 3; j++) { c += (u128)a[j] * b[i] + t[j]; t[j] = (u64)c; c >>= 64; }
        c += t[3]; t[3] = (u64)c; t[4] = (u64)(c >> 64);
        u64 m = t[0] * M->ninv; c = ((u128)m * M->N[0] + t[0]) >> 64;
        for (int j = 1; j < 3; j++) { c += (u128)m * M->N[j] + t[j]; t[j - 1] = (u64)c; c >>= 64; }
        c += t[3]; t[2] = (u64)c; t[3] = t[4] + (u64)(c >> 64); }
    if (t[3] || geq(t, M->N)) sub3(t, M->N);
    r[0] = t[0]; r[1] = t[1]; r[2] = t[2]; }
// n odd, 2^64 <= n < 2^65.  returns 1 if 2^((n-1)/2) == +-1 mod n^2; v = 2^(-(n-1)/2) mod n^2
static int wtest(u128 n, u64 *v){ mod_t M; u64 n0 = (u64)n, n1 = (u64)(n >> 64);
    u128 lo = (u128)n0 * n0; u128 mid = (u128)n0 * n1 * 2; u128 s = (lo >> 64) + (u64)mid; M.N[0] = (u64)lo; M.N[1] = (u64)s; M.N[2] = (u64)(s >> 64) + (u64)(mid >> 64) + n1 * n1;
    u64 inv = M.N[0]; for (int i = 0; i < 6; i++) inv *= 2 - M.N[0] * inv; M.ninv = (u64)0 - inv;
    u128 E = (n - 1) / 2; int nb = 64; while (!((E >> (nb - 1)) & 1)) nb--;                 // E has 64 bits here
    int c = (int)(E >> (nb - 7)); u64 x[3] = {0, 0, 0}; int sh = 192 - c; x[sh / 64] = 1ULL << (sh % 64);       // 64 <= c <= 127 -> x <= 2^128 <= N
    if (geq(x, M.N)) sub3(x, M.N);
    for (int i = nb - 8; i >= 0; i--) { mmul(x, x, x, &M);
        if ((E >> i) & 1) { u64 cy = 0; if (x[0] & 1) { u128 a = 0; for (int k = 0; k < 3; k++) { a += (u128)x[k] + M.N[k]; x[k] = (u64)a; a >>= 64; } cy = (u64)a; }
            x[0] = (x[0] >> 1) | (x[1] << 63); x[1] = (x[1] >> 1) | (x[2] << 63); x[2] = (x[2] >> 1) | (cy << 63); } }
    u64 one[3] = {1, 0, 0}; mmul(x, one, x, &M); if (v) { v[0] = x[0]; v[1] = x[1]; v[2] = x[2]; }
    u64 nm1[3] = {M.N[0] - 1, M.N[1], M.N[2]};
    return (x[0] == 1 && !x[1] && !x[2]) || (x[0] == nm1[0] && x[1] == nm1[1] && x[2] == nm1[2]); }
#ifndef NOMAIN
int main(int argc, char **argv){
    if (argc > 1) { for (int i = 1; i < argc; i++) { u128 n = ((u128)1 << 64) + strtoull(argv[i], 0, 10); u64 v[3]; int h = wtest(n, v); printf("%s %d %llu %llu %llu\n", argv[i], h, (unsigned long long)v[2], (unsigned long long)v[1], (unsigned long long)v[0]); } return 0; }
    const u64 NODD = 1ULL << 30;                                                   // odd n = 2^64 + 1 + 2j
    double t0 = now(); u64 LIM = 1ULL << 32; unsigned char *cs = calloc(LIM / 16 + 1, 1); uint32_t *pr = malloc(4ULL * 204000000); u64 np = 0;
    for (u64 i = 3; i < LIM; i += 2) if (!(cs[i >> 4] >> ((i >> 1) & 7) & 1)) { pr[np++] = (uint32_t)i; if (i < 65536) for (u64 k = i * i; k < LIM; k += 2 * i) cs[k >> 4] |= 1 << ((k >> 1) & 7); }
    free(cs); printf("odd primes below 2^32: %llu (%.1f s to generate)\n", (unsigned long long)np, now() - t0);
    unsigned char *bm = calloc(NODD / 8, 1); u64 pi = 0; double tsieve = 0, ttest_per;
    { double a = now(); int h = 0; for (int i = 0; i < 20000; i++) h += wtest(((u128)1 << 64) + 1 + 2 * (u64)i * 1009, 0); ttest_per = (now() - a) / 20000; printf("test cost above 2^64: %.1f ns per candidate (hits in sample: %d)\n", ttest_per * 1e9, h); }
    u64 cand[32]; double ts[32]; int lb[32], nr = 0;
    for (int b = 10; b <= 32; b += (b < 16 ? 3 : 4)) { u64 B = b == 32 ? LIM : 1ULL << b; double a = now();
        for (; pi < np && pr[pi] < B; pi++) { u64 q = pr[pi]; u64 r = (u64)((((u128)1 << 64) + 1) % q); u64 j = r == 0 ? 0 : ((q - r) & 1 ? (2 * q - r) / 2 : (q - r) / 2);
            for (; j < NODD; j += q) bm[j >> 3] |= 1 << (j & 7); }
        tsieve += now() - a; u64 c = 0; for (u64 i = 0; i < NODD / 8; i += 8) c += __builtin_popcountll(~*(u64 *)(bm + i));
        lb[nr] = b; cand[nr] = c; ts[nr] = tsieve; nr++; }
    double tot16 = 0; for (int i = 0; i < nr; i++) if (lb[i] == 16) tot16 = ts[i] + cand[i] * ttest_per;
    printf("%8s %14s %10s %10s %10s %10s %9s\n", "sieve<=", "candidates", "per prime", "sieve s", "test s", "total s", "vs 2^16");
    for (int i = 0; i < nr; i++) printf("    2^%-2d %14llu %10.3f %10.1f %10.1f %10.1f %8.2fx\n", lb[i], (unsigned long long)cand[i], (double)cand[i] / cand[nr - 1], ts[i], cand[i] * ttest_per, ts[i] + cand[i] * ttest_per, tot16 / (ts[i] + cand[i] * ttest_per));
    double a = now(); u64 hits = 0, done = 0; for (u64 j = 0; j < NODD && done < 2000000; j++) if (!(bm[j >> 3] >> (j & 7) & 1)) { hits += wtest(((u128)1 << 64) + 1 + 2 * j, 0); done++; }
    printf("full test on the first %llu survivors above 2^64: %.1f ns each, hits %llu\n", (unsigned long long)done, (now() - a) / done * 1e9, (unsigned long long)hits);
    return 0; }
#endif
