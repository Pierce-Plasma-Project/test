// Cheaper test for n in [2^64, 2^65): n^2 < 2^130, so the top limb of every residue and of the modulus is at most 3.
// A dedicated Montgomery squaring uses that: 3 multiplications for the low 128-bit square, shifts/adds for the top limb,
// and a 3-round reduction (2 full multiplications per round plus a tiny one).  Compared with the general 3-limb version.
#define NOMAIN
#include "deep65.c"
static inline void msqr(u64 *x, const mod_t *M){ u64 x0 = x[0], x1 = x[1], x2 = x[2]; u64 t[6];
    u128 p00 = (u128)x0 * x0, p01 = (u128)x0 * x1, p11 = (u128)x1 * x1;
    u128 c = (p00 >> 64) + (u64)p01 + (u64)p01; t[0] = (u64)p00; t[1] = (u64)c;
    c = (c >> 64) + (p01 >> 64) + (p01 >> 64) + (u64)p11; t[2] = (u64)c;
    c = (c >> 64) + (p11 >> 64); t[3] = (u64)c; t[4] = (u64)(c >> 64); t[5] = 0;
    // + 2*x2*X*2^128 + x2^2*2^256   (x2 <= 3)
    u64 d = 2 * x2; c = (u128)d * x0 + t[2]; t[2] = (u64)c; c = (c >> 64) + (u128)d * x1 + t[3]; t[3] = (u64)c; c = (c >> 64) + t[4] + x2 * x2; t[4] = (u64)c; t[5] = (u64)(c >> 64);
    { const u64 N0 = M->N[0], N1 = M->N[1], N2 = M->N[2], ni = M->ninv; u64 m;
      m = t[0] * ni; c = ((u128)m * N0 + t[0]) >> 64; c += (u128)m * N1 + t[1]; t[1] = (u64)c; c >>= 64; c += (u128)m * N2 + t[2]; t[2] = (u64)c; c >>= 64;
      c += t[3]; t[3] = (u64)c; c >>= 64; c += t[4]; t[4] = (u64)c; t[5] += (u64)(c >> 64);
      m = t[1] * ni; c = ((u128)m * N0 + t[1]) >> 64; c += (u128)m * N1 + t[2]; t[2] = (u64)c; c >>= 64; c += (u128)m * N2 + t[3]; t[3] = (u64)c; c >>= 64;
      c += t[4]; t[4] = (u64)c; t[5] += (u64)(c >> 64);
      m = t[2] * ni; c = ((u128)m * N0 + t[2]) >> 64; c += (u128)m * N1 + t[3]; t[3] = (u64)c; c >>= 64; c += (u128)m * N2 + t[4]; t[4] = (u64)c; t[5] += (u64)(c >> 64); }
    x[0] = t[3]; x[1] = t[4]; x[2] = t[5]; if (geq(x, M->N)) sub3(x, M->N); }
static int wtest2(u128 n, u64 *v){ mod_t M; u64 n0 = (u64)n, n1 = (u64)(n >> 64);
    u128 lo = (u128)n0 * n0; u128 mid = (u128)n0 * n1 * 2; u128 s = (lo >> 64) + (u64)mid; M.N[0] = (u64)lo; M.N[1] = (u64)s; M.N[2] = (u64)(s >> 64) + (u64)(mid >> 64) + n1 * n1;
    u64 inv = M.N[0]; for (int i = 0; i < 6; i++) inv *= 2 - M.N[0] * inv; M.ninv = (u64)0 - inv;
    u128 E = (n - 1) / 2; int nb = 64; while (!((E >> (nb - 1)) & 1)) nb--;
    int c = (int)(E >> (nb - 7)); u64 x[3] = {0, 0, 0}; int sh = 192 - c; x[sh / 64] = 1ULL << (sh % 64); if (geq(x, M.N)) sub3(x, M.N);
    for (int i = nb - 8; i >= 0; i--) { msqr(x, &M);
        if ((E >> i) & 1) { u64 cy = 0; if (x[0] & 1) { u128 a = 0; for (int k = 0; k < 3; k++) { a += (u128)x[k] + M.N[k]; x[k] = (u64)a; a >>= 64; } cy = (u64)a; }
            x[0] = (x[0] >> 1) | (x[1] << 63); x[1] = (x[1] >> 1) | (x[2] << 63); x[2] = (x[2] >> 1) | (cy << 63); } }
    u64 one[3] = {1, 0, 0}; mmul(x, one, x, &M); if (v) { v[0] = x[0]; v[1] = x[1]; v[2] = x[2]; }
    return (x[0] == 1 && !x[1] && !x[2]) || (x[0] == M.N[0] - 1 && x[1] == M.N[1] && x[2] == M.N[2]); }
int main(){ long n = 1000000, bad = 0; u128 base = ((u128)1 << 64) + 1; double tg = 1e9, ts = 1e9, t0;
    for (long i = 0; i < 300000; i++) { u64 a[3], b[3]; u128 m = base + 2 * (u64)(i * 7919 + (i < 1000 ? 0 : (u64)i * 0x9E3779B97F4A7C15ULL >> 2)); m |= 1; if (m >> 65) m = base + 2 * i;
        wtest(m, a); wtest2(m, b); bad += a[0] != b[0] || a[1] != b[1] || a[2] != b[2]; }
    long hg = 0, hs = 0; u64 xg = 0, xs = 0, v[3];
    for (int rep = 0; rep < 3; rep++) {
        t0 = now(); for (long i = 0; i < n; i++) { hg += wtest(base + 2 * i * 1009, v); xg ^= v[0]; } t0 = now() - t0; if (t0 < tg) tg = t0;
        t0 = now(); for (long i = 0; i < n; i++) { hs += wtest2(base + 2 * i * 1009, v); xs ^= v[0]; } t0 = now() - t0; if (t0 < ts) ts = t0; }
    printf("checksums %llx %llx  hits %ld %ld\n", (unsigned long long)xg, (unsigned long long)xs, hg, hs);
    printf("mismatches on 300000 odd n across [2^64, 2^65): %ld\n", bad);
    printf("general 3-limb test     : %.1f ns\n", tg / n * 1e9);
    printf("specialised squaring    : %.1f ns   speedup %.2fx\n", ts / n * 1e9, tg / ts);
    return 0; }
