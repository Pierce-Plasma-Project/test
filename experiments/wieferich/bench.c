// CPU micro-benchmarks for the cost-reduction ideas (single thread).  Reads primes from data/heldout.u64 (p only).
#define NOMAIN
#include "gen.c"
#include <time.h>
static double now(){ struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }
// baseline: 2^((p-1)/2) mod p^2 == +-1, square-and-double, split form
static int base_test(u64 p){ u128 m = (((u128)1) << 70) / p; u64 e = (p - 1) / 2, a = 1, b = 0, hi, lo, t;
    for (int i = 63 - __builtin_clzll(e); i >= 0; i--) {
        hi = divmod((u128)a * a, p, m, &lo); divmod((u128)2 * a * b + hi, p, m, &t); a = lo; b = t;
        if ((e >> i) & 1) { a <<= 1; b <<= 1; if (a >= p) { a -= p; b++; } if (b >= p) b -= p; } }
    return (a == 1 && b == 0) || (a == p - 1 && b == p - 1); }
// C1: start from 2^(top bits of e) directly (value < p), skipping the first squarings
static int init_test(u64 p){ u128 m = (((u128)1) << 70) / p; u64 e = (p - 1) / 2, a, b = 0, hi, lo, t;
    int n = 64 - __builtin_clzll(e), k = 1; while (k < n && (e >> (n - k - 1)) < (u64)(63 - __builtin_clzll(p))) k++;
    a = 1ULL << (e >> (n - k));
    for (int i = n - k - 1; i >= 0; i--) {
        hi = divmod((u128)a * a, p, m, &lo); divmod((u128)2 * a * b + hi, p, m, &t); a = lo; b = t;
        if ((e >> i) & 1) { a <<= 1; b <<= 1; if (a >= p) { a -= p; b++; } if (b >= p) b -= p; } }
    return (a == 1 && b == 0) || (a == p - 1 && b == p - 1); }
// C2 stage 1: the same chain mod p only (Euler test), i.e. the 'a' half of the split arithmetic
static int euler_test(u64 p){ u128 m = (((u128)1) << 70) / p; u64 e = (p - 1) / 2, a = 1, lo;
    for (int i = 63 - __builtin_clzll(e); i >= 0; i--) { divmod((u128)a * a, p, m, &lo); a = lo; if ((e >> i) & 1) { a <<= 1; if (a >= p) a -= p; } }
    return a == 1 || a == p - 1; }
int main(){ long n = 2000000; u64 *P = malloc(8 * n), *buf = malloc(16 * n);
    FILE *f = fopen("data/heldout.u64", "rb"); fseek(f, -16 * n, SEEK_END); if (fread(buf, 16, n, f) != (size_t)n) return 1; fclose(f);
    for (long i = 0; i < n; i++) P[i] = buf[2 * i];
    long h0 = 0, h1 = 0, h2 = 0; double t0, tb = 1e9, ti = 1e9, te = 1e9;
    for (int rep = 0; rep < 3; rep++) {
        t0 = now(); h0 = 0; for (long i = 0; i < n; i++) h0 += base_test(P[i]); t0 = now() - t0; if (t0 < tb) tb = t0;
        t0 = now(); h1 = 0; for (long i = 0; i < n; i++) h1 += init_test(P[i]); t0 = now() - t0; if (t0 < ti) ti = t0;
        t0 = now(); h2 = 0; for (long i = 0; i < n; i++) h2 += euler_test(P[i]); t0 = now() - t0; if (t0 < te) te = t0; }
    double ts = now(); u64 acc = 0; for (long i = 0; i < n; i++) acc += (u64)((((u128)1) << 70) / P[i]); ts = now() - ts;
    printf("Barrett setup (one 128-bit division, common to all three): %.1f ns  [%llu]\n", ts / n * 1e9, (unsigned long long)(acc & 1));
    // agreement check on composites as well
    long dis = 0; for (u64 x = 9000000001ULL; x < 9000400001ULL; x += 2) dis += base_test(x) != init_test(x);
    printf("primes near 1e10, n=%ld\n", n);
    printf("baseline full test        : %.1f ns  (hits %ld)\n", tb / n * 1e9, h0);
    printf("C1 top-bits start         : %.1f ns  (hits %ld, disagreements on 200k odd n: %ld)  speedup %.3f\n", ti / n * 1e9, h1, dis, tb / ti);
    printf("C2 Euler stage (mod p)    : %.1f ns  (pass %ld)  ratio to full %.3f\n", te / n * 1e9, h2, te / tb);
    return 0; }
