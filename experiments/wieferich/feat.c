// Arithmetic features for every prime in data/explore.u32 (p < 2^30).  Output: data/feat.u32, 12 x uint32 per prime:
//  0 idx   = (p-1)/ord_p(2)            1 om1 = omega(p-1)      2 P1 = largest prime factor of p-1
//  3 om2   = omega(p+1)                4 P2  = largest prime factor of p+1
//  5 sq    = bit0: p-1 has an odd square factor, bit1: p+1 has an odd square factor
//  6 a, 7 b : p = a^2 + b^2, a odd (p = 1 mod 4, else 0)
//  8 x2     : p = x^2 + 2y^2 (p = 1,3 mod 8, else 0)  -> x
//  9 x3     : p = x^2 + 3y^2 (p = 1 mod 3, else 0)    -> x
// 10 fibq   : F_{p-(5/p)}/p mod p  (Wall-Sun-Sun quotient)
// 11 ordv   : 2-adic valuation of ord_p(2)
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <omp.h>
typedef uint64_t u64; typedef uint32_t u32; typedef unsigned __int128 u128;
static u32 sp[4000]; static int nsp;
static inline u64 pw(u64 b, u64 e, u64 p){ u64 r = 1; b %= p; while (e) { if (e & 1) r = r * b % p; b = b * b % p; e >>= 1; } return r; }
static int factor(u32 n, u32 *f, int *sq){ int k = 0; *sq = 0;
    for (int i = 0; i < nsp && (u64)sp[i]*sp[i] <= n; i++) if (n % sp[i] == 0) { f[k++] = sp[i]; n /= sp[i]; int c = 1; while (n % sp[i] == 0) { n /= sp[i]; c++; } if (c > 1 && sp[i] > 2) *sq = 1; }
    if (n > 1) f[k++] = n; return k; }
static u64 sqrtm(u64 n, u64 p){ // Tonelli-Shanks, n a QR
    if ((p & 3) == 3) return pw(n, (p + 1) / 4, p);
    u64 q = p - 1; int s = 0; while (!(q & 1)) { q >>= 1; s++; }
    u64 z = 2; while (pw(z, (p - 1) / 2, p) != p - 1) z++;
    u64 c = pw(z, q, p), r = pw(n, (q + 1) / 2, p), t = pw(n, q, p); int m = s;
    while (t != 1) { int i = 0; u64 tt = t; while (tt != 1) { tt = tt * tt % p; i++; }
        u64 b = c; for (int j = 0; j < m - i - 1; j++) b = b * b % p;
        r = r * b % p; c = b * b % p; t = t * c % p; m = i; }
    return r; }
static u32 corn(u64 p, u64 d){ // x with x^2 + d y^2 = p (assumes solvable)
    u64 r = sqrtm(p - d, p); if (2 * r < p) r = p - r; u64 a = p, b = r;
    while (b * b >= p) { u64 t = a % b; a = b; b = t; }
    return (u32)b; }
static u32 fibq(u64 p){ int r5 = p % 5; int eps = (r5 == 1 || r5 == 4) ? 1 : -1; u64 n = p - eps, M = p * p; u64 a = 0, b = 1; // F(k),F(k+1)
    for (int i = 63 - __builtin_clzll(n); i >= 0; i--) {
        u64 t = (2 * b + M - a) % M; u64 c = (u64)((u128)a * t % M); u64 d = (u64)(((u128)a * a + (u128)b * b) % M);
        if ((n >> i) & 1) { a = d; b = (c + d) % M; } else { a = c; b = d; } }
    return (u32)(a / p); }
int main(){
    for (u32 i = 2; i < 31700; i++) { int ok = 1; for (u32 j = 2; j * j <= i; j++) if (i % j == 0) { ok = 0; break; } if (ok) sp[nsp++] = i; }
    FILE *f = fopen("data/explore.u32", "rb"); fseek(f, 0, SEEK_END); long N = ftell(f) / 20; rewind(f);
    u32 *in = malloc(20L * N); if (fread(in, 20, N, f) != (size_t)N) return 1; fclose(f);
    u32 *out = malloc(48L * N);
    #pragma omp parallel for schedule(dynamic, 65536)
    for (long i = 0; i < N; i++) { u64 p = in[5 * i]; u32 *o = out + 12 * i; u32 fa[16]; int sq1, sq2;
        int k = factor(p - 1, fa, &sq1); u64 ord = p - 1;
        for (int j = 0; j < k; j++) while (ord % fa[j] == 0 && pw(2, ord / fa[j], p) == 1) ord /= fa[j];
        o[0] = (p - 1) / ord; o[1] = k; o[2] = fa[k - 1]; o[11] = __builtin_ctzll(ord);
        k = factor(p + 1, fa, &sq2); o[3] = k; o[4] = fa[k - 1]; o[5] = sq1 | (sq2 << 1);
        o[6] = o[7] = o[8] = o[9] = 0;
        if ((p & 3) == 1) { u32 a = corn(p, 1); u64 b2 = p - (u64)a * a; u32 b = (u32)__builtin_sqrtl((long double)b2); if (!(a & 1)) { u32 t = a; a = b; b = t; } o[6] = a; o[7] = b; }
        if ((p & 7) == 1 || (p & 7) == 3) o[8] = corn(p, 2);
        if (p % 3 == 1) o[9] = corn(p, 3);
        o[10] = fibq(p);
    }
    f = fopen("data/feat.u32", "wb"); fwrite(out, 48, N, f); fclose(f); return 0; }
