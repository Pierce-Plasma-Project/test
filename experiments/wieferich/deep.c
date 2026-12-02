// Candidate-list shrink at 64-bit scale: how many composites reach the Wieferich test as a function of sieve depth,
// and what the whole pipeline costs (single CPU thread).
// Window: odd n in [2^62, 2^62 + 2^31).  Sieve by all primes <= B for B = 2^10 .. 2^31 (2^31 = sqrt of the top of the window: only primes survive).
// Test: 2^(-(n-1)/2) mod n^2 == +-1 with 128-bit Montgomery arithmetic, division-free start (see verify_noR.py).
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
typedef uint64_t u64; typedef unsigned __int128 u128;
static double now(){ struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }
static inline u128 mulhi128(u128 a, u128 b, u128 *lo){ u64 a0 = (u64)a, a1 = (u64)(a >> 64), b0 = (u64)b, b1 = (u64)(b >> 64);
    u128 p00 = (u128)a0 * b0, p01 = (u128)a0 * b1, p10 = (u128)a1 * b0, p11 = (u128)a1 * b1;
    u128 mid = (p00 >> 64) + (u64)p01 + (u64)p10; *lo = (mid << 64) | (u64)p00;
    return p11 + (p01 >> 64) + (p10 >> 64) + (mid >> 64); }
static inline u128 redc(u128 thi, u128 tlo, u128 N, u128 Ninv){ u128 m = tlo * Ninv, mlo; u128 mh = mulhi128(m, N, &mlo);
    u128 s = tlo + mlo; u128 r = thi + mh + (s < tlo); return r >= N ? r - N : r; }       // thi < N, mh < N, N < 2^126: no overflow
// returns 1 if 2^((n-1)/2) == +-1 mod n^2 ; *v gets 2^(-(n-1)/2) mod n^2
static int wtest(u64 n, u128 *v){ u128 N = (u128)n * n; u128 inv = (u128)n; for (int i = 0; i < 7; i++) inv *= 2 - (u128)n * inv;   // n^-1 mod 2^128
    u128 Ninv = (u128)0 - inv * inv;                                             // -N^-1 mod 2^128
    u64 E = (n - 1) / 2; int nb = 64 - __builtin_clzll(E), j = 1; while (j < nb && (E >> (nb - j - 1)) <= 127) j++;
    u128 x = (u128)1 << (128 - (int)(E >> (nb - j))), lo, hi;
    if (x >= N) x %= N;
    for (int i = nb - j - 1; i >= 0; i--) { hi = mulhi128(x, x, &lo); x = redc(hi, lo, N, Ninv); if ((E >> i) & 1) x = (x & 1) ? (x + N) >> 1 : x >> 1; }
    x = redc(0, x, N, Ninv); if (v) *v = x; return x == 1 || x == N - 1; }
int main(int argc, char **argv){
    if (argc > 1) { for (int i = 1; i < argc; i++) { u64 n = strtoull(argv[i], 0, 10); u128 v; int h = wtest(n, &v); printf("%llu %d %llu %llu\n", (unsigned long long)n, h, (unsigned long long)(v >> 64), (unsigned long long)v); } return 0; }
    const u64 LO = (1ULL << 62) + 1, NODD = 1ULL << 30;                          // odd n = LO + 2j
    double t0 = now(); u64 LIM = 1ULL << 31; unsigned char *cs = calloc(LIM / 16 + 1, 1); uint32_t *pr = malloc(4ULL * 110000000); u64 np = 0;
    for (u64 i = 3; i < LIM; i += 2) if (!(cs[i >> 4] >> ((i >> 1) & 7) & 1)) { pr[np++] = (uint32_t)i; if (i < 46341) for (u64 k = i * i; k < LIM; k += 2 * i) cs[k >> 4] |= 1 << ((k >> 1) & 7); }
    free(cs); printf("odd primes below 2^31: %llu (%.1f s to generate)\n", (unsigned long long)np, now() - t0);
    unsigned char *bm = calloc(NODD / 8, 1); u64 pi = 0; double tsieve = 0; double ttest_per = 0;
    { u64 smp[20000]; int k = 0; for (u64 j = 0; k < 20000; j += 1009) smp[k++] = LO + 2 * j; double a = now(); int h = 0; for (int i = 0; i < 20000; i++) h += wtest(smp[i], 0); ttest_per = (now() - a) / 20000; printf("test cost: %.1f ns per candidate (hits in sample: %d)\n", ttest_per * 1e9, h); }
    printf("%8s %14s %10s %12s %12s %12s %10s\n", "sieve<=", "candidates", "per prime", "sieve s", "test s", "total s", "vs 2^16");
    double tot16 = 0; u64 cand[32]; double ts[32], tt[32]; int lb[32], nr = 0;
    for (int b = 10; b <= 31; b += (b < 16 ? 3 : (b < 28 ? 4 : 3))) { u64 B = 1ULL << b; double a = now();
        for (; pi < np && pr[pi] < B; pi++) { u64 q = pr[pi]; u64 r = LO % q; u64 j = r == 0 ? 0 : ((q - r) & 1 ? (2 * q - r) / 2 : (q - r) / 2);   // smallest j with LO + 2j = 0 mod q
            for (; j < NODD; j += q) bm[j >> 3] |= 1 << (j & 7); }
        tsieve += now() - a; u64 c = 0; for (u64 i = 0; i < NODD / 8; i += 8) c += __builtin_popcountll(~*(u64 *)(bm + i));
        lb[nr] = b; cand[nr] = c; ts[nr] = tsieve; tt[nr] = c * ttest_per; nr++; }
    u64 primes = cand[nr - 1];
    for (int i = 0; i < nr; i++) if (lb[i] == 16) tot16 = ts[i] + tt[i];
    for (int i = 0; i < nr; i++) printf("    2^%-2d %14llu %10.3f %12.1f %12.1f %12.1f %9.2fx\n", lb[i], (unsigned long long)cand[i], (double)cand[i] / primes, ts[i], tt[i], ts[i] + tt[i], tot16 / (ts[i] + tt[i]));
    // run the real test on every prime of the window (also a correctness run: expect no hits)
    double a = now(); u64 hits = 0, done = 0; for (u64 j = 0; j < NODD && done < 3000000; j++) if (!(bm[j >> 3] >> (j & 7) & 1)) { hits += wtest(LO + 2 * j, 0); done++; }
    printf("full test on the first %llu primes of the window: %.1f ns each, hits %llu\n", (unsigned long long)done, (now() - a) / done * 1e9, (unsigned long long)hits);
    return 0; }
