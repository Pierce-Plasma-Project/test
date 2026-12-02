// C9 "deferred lift": the split chain x = a + b*p has an 'a' half that is exactly the Euler test mod n and a 'b' half
// (b' = 2ab + floor(a^2/n)) that is only meaningful when n is prime.  Run the 'a' half alone, keep its trajectory
// (a_i, carry_i), and run the 'b' half only for candidates that pass.  Composites then cost half a test; primes cost the same.
// Candidates: odd n near 9e9 that survive a sieve by primes <= B (B chosen to give different prime fractions).
#define NOMAIN
#include "gen.c"
#include <time.h>
static double now(){ struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }
#define FAIL (~0ULL)
// returns b of 2^((n-1)/2) = a + b n when a = +-1, else FAIL
static u64 full(u64 p){ u128 m = (((u128)1) << 70) / p; u64 e = (p - 1) / 2, a = 1, b = 0, hi, lo, t;
    for (int i = 63 - __builtin_clzll(e); i >= 0; i--) {
        hi = divmod((u128)a * a, p, m, &lo); divmod((u128)2 * a * b + hi, p, m, &t); a = lo; b = t;
        if ((e >> i) & 1) { a <<= 1; b <<= 1; if (a >= p) { a -= p; b++; } if (b >= p) b -= p; } }
    return (a == 1 || a == p - 1) ? b : FAIL; }
static u64 deferred(u64 p){ u128 m = (((u128)1) << 70) / p; u64 e = (p - 1) / 2, a = 1, lo; u64 A[64], H[64]; unsigned char C[64]; int top = 63 - __builtin_clzll(e);
    for (int i = top; i >= 0; i--) { A[i] = a; H[i] = divmod((u128)a * a, p, m, &lo); a = lo; C[i] = 0;
        if ((e >> i) & 1) { a <<= 1; if (a >= p) { a -= p; C[i] = 1; } } }
    if (a != 1 && a != p - 1) return FAIL;
    u64 b = 0, t;
    for (int i = top; i >= 0; i--) { divmod((u128)2 * A[i] * b + H[i], p, m, &t); b = t;
        if ((e >> i) & 1) { b = 2 * b + C[i]; if (b >= p) b -= p; if (b >= p) b -= p; } }
    return b; }
int main(){ u64 LO = 9000000001ULL; long W = 6000000; char *sv = malloc(W); u64 *cand = malloc(8 * W);
    int Bs[3] = {30, 1000, 100000};
    for (int t = 0; t < 3; t++) { int B = Bs[t]; for (long j = 0; j < W; j++) sv[j] = 0;
        for (u64 q = 3; q <= (u64)B; q += 2) { int pr = 1; for (u64 r = 3; r * r <= q; r += 2) if (q % r == 0) pr = 0; if (!pr) continue;
            u64 st = (LO + q - 1) / q * q; if (!(st & 1)) st += q; for (u64 j = (st - LO) / 2; j < (u64)W; j += q) sv[j] = 1; }
        long n = 0; for (long j = 0; j < W; j++) if (!sv[j]) cand[n++] = LO + 2 * j;
        long np = 0, bad = 0; double tf = 1e9, td = 1e9, t0;
        for (int rep = 0; rep < 3; rep++) { u64 x1 = 0, x2 = 0;
            t0 = now(); np = 0; for (long i = 0; i < n; i++) { u64 r = full(cand[i]); if (r != FAIL) { np++; x1 ^= r; } } t0 = now() - t0; if (t0 < tf) tf = t0;
            t0 = now(); for (long i = 0; i < n; i++) { u64 r = deferred(cand[i]); if (r != FAIL) x2 ^= r; } t0 = now() - t0; if (t0 < td) td = t0;
            bad += x1 != x2; }
        for (long i = 0; i < n; i += 97) bad += full(cand[i]) != deferred(cand[i]);
        printf("sieve to %6d: %8ld candidates, %.1f%% pass the Euler stage | full %.1f ns | deferred lift %.1f ns | speedup %.3f | mismatches %ld\n", B, n, 100.0 * np / n, tf / n * 1e9, td / n * 1e9, tf / td, bad); }
    return 0; }
