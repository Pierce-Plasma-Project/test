// Third feature set for primes in data/explore.u32 (needs data/feat.u32).  Output data/feat3.u32, 16 x uint32 per prime:
//  0 flags: bit0 binary reversal of p is prime, bit1 decimal reversal is prime, bits 2..6: k*p+1 prime for k = 4,6,8,10,12
//  1,2,3 number of roots mod p of x^3-x-1, x^4-x-1, x^5-x-1
//  4,5,6 index of 5, 7, 10 in F_p^*
//  7 mask: bit k set if p+2^k is prime (k = 3..20)      8 mask: bit k set if p-2^k is prime (k = 3..20, 2^k < p)
//  9 (p-(5/p))/z(p), z = Fibonacci entry point         10 Pell quotient P_{p-(2/p)}/p mod p
// 11 Fermat quotient to the base g = least primitive root
// 12 d(p-1)   13 d(p+1)   14 second largest distinct prime factor of p-1 (1 if none)
// 15 omega(ord_p(2)) | (ord_p(2) prime ? 256 : 0)
#define NOMAIN
#include "gen.c"
typedef uint32_t u32;
static u32 sp[5000]; static int nsp;
static inline u64 mm(u64 a, u64 b, u64 n){ return (u64)((u128)a * b % n); }
static u64 pw(u64 b, u64 e, u64 n){ u64 r = 1; b %= n; while (e) { if (e & 1) r = mm(r, b, n); b = mm(b, b, n); e >>= 1; } return r; }
static int mr(u64 n){ if (n < 2) return 0; static const u64 sm[] = {2,3,5,7,11,13,17,19,23,29,31,37};
    for (int i = 0; i < 12; i++) { if (n == sm[i]) return 1; if (n % sm[i] == 0) return 0; }
    u64 d = n - 1; int s = 0; while (!(d & 1)) { d >>= 1; s++; }
    for (int i = 0; i < 7; i++) { u64 x = pw(sm[i], d, n); if (x == 1 || x == n - 1) continue; int ok = 0;
        for (int r = 1; r < s; r++) { x = mm(x, x, n); if (x == n - 1) { ok = 1; break; } } if (!ok) return 0; }
    return 1; }
static int factor(u64 n, u64 *f, int *e){ int k = 0;
    for (int i = 0; i < nsp && (u64)sp[i] * sp[i] <= n; i++) if (n % sp[i] == 0) { f[k] = sp[i]; e[k] = 0; while (n % sp[i] == 0) { n /= sp[i]; e[k]++; } k++; }
    if (n > 1) { f[k] = n; e[k] = 1; k++; } return k; }
static u32 index_of(u64 g, u64 p, u64 *f, int k){ u64 ord = p - 1; for (int j = 0; j < k; j++) while (ord % f[j] == 0 && pw(g, ord / f[j], p) == 1) ord /= f[j]; return (p - 1) / ord; }
// polynomials mod p, degree < d, modulus x^d - x - 1
static void pmul(const u64 *a, const u64 *b, u64 *r, int d, u64 p){ u64 t[10] = {0};
    for (int i = 0; i < d; i++) if (a[i]) for (int j = 0; j < d; j++) t[i + j] = (t[i + j] + a[i] * b[j]) % p;
    for (int i = 2 * d - 2; i >= d; i--) if (t[i]) { t[i - d + 1] = (t[i - d + 1] + t[i]) % p; t[i - d] = (t[i - d] + t[i]) % p; t[i] = 0; }
    for (int i = 0; i < d; i++) r[i] = t[i]; }
static int nroots(int d, u64 p){ u64 r[5] = {1,0,0,0,0}, b[5] = {0,1,0,0,0}; u64 e = p;
    while (e) { if (e & 1) pmul(r, b, r, d, p); pmul(b, b, b, d, p); e >>= 1; }
    // gcd(x^p - x, x^d - x - 1)
    u64 A[7] = {0}, B[7] = {0}; A[0] = p - 1; A[1] = p - 1; A[d] = 1; for (int i = 0; i < d; i++) B[i] = r[i]; B[1] = (B[1] + p - 1) % p;
    int da = d, db = d - 1; while (db >= 0 && !B[db]) db--;
    while (db >= 0) { u64 inv = pw(B[db], p - 2, p);
        while (da >= db) { u64 c = A[da] * inv % p; if (c) for (int i = 0; i <= db; i++) A[da - db + i] = (A[da - db + i] + (p - c) * B[i]) % p; da--; while (da >= 0 && !A[da]) da--; if (da < 0) break; }
        u64 T[7]; for (int i = 0; i < 7; i++) { T[i] = A[i]; A[i] = B[i]; B[i] = T[i]; } int t = da; da = db; db = t; }
    return da; }
static void fibpair(u64 n, u64 M, u64 *Fn, u64 *Fn1){ u64 a = 0, b = 1;
    for (int i = n ? 63 - __builtin_clzll(n) : -1; i >= 0; i--) { u64 t = (2 * b % M + M - a) % M; u64 c = mm(a, t, M); u64 dd = (mm(a, a, M) + mm(b, b, M)) % M;
        if ((n >> i) & 1) { a = dd; b = (c + dd) % M; } else { a = c; b = dd; } }
    *Fn = a; *Fn1 = b; }
static u32 pellq(u64 p){ int r8 = p & 7; u64 n = (r8 == 1 || r8 == 7) ? p - 1 : p + 1, M = p * p; // matrix [[2,1],[1,0]]^n -> entry [0][1] = P_n
    u64 r[4] = {1,0,0,1}, b[4] = {2,1,1,0};
    while (n) { u64 t[4];
        if (n & 1) { t[0] = (mm(r[0],b[0],M) + mm(r[1],b[2],M)) % M; t[1] = (mm(r[0],b[1],M) + mm(r[1],b[3],M)) % M; t[2] = (mm(r[2],b[0],M) + mm(r[3],b[2],M)) % M; t[3] = (mm(r[2],b[1],M) + mm(r[3],b[3],M)) % M; for (int i = 0; i < 4; i++) r[i] = t[i]; }
        t[0] = (mm(b[0],b[0],M) + mm(b[1],b[2],M)) % M; t[1] = (mm(b[0],b[1],M) + mm(b[1],b[3],M)) % M; t[2] = (mm(b[2],b[0],M) + mm(b[3],b[2],M)) % M; t[3] = (mm(b[2],b[1],M) + mm(b[3],b[3],M)) % M; for (int i = 0; i < 4; i++) b[i] = t[i];
        n >>= 1; }
    if (r[1] % p) { fprintf(stderr, "pell error %llu\n", (unsigned long long)p); exit(1); }
    return (u32)(r[1] / p); }
int main(){
    for (u32 i = 2; i < 47000 && nsp < 5000; i++) { int ok = 1; for (u32 j = 2; j * j <= i; j++) if (i % j == 0) { ok = 0; break; } if (ok) sp[nsp++] = i; }
    FILE *f = fopen("data/explore.u32", "rb"); fseek(f, 0, SEEK_END); long N = ftell(f) / 20; rewind(f);
    u32 *in = malloc(20L * N); if (fread(in, 20, N, f) != (size_t)N) return 1; fclose(f);
    u32 *idx2 = malloc(4L * N); f = fopen("data/feat.u32", "rb"); { u32 *tmp = malloc(48 * 65536); long done = 0; size_t g; while ((g = fread(tmp, 48, 65536, f)) > 0) { for (size_t i = 0; i < g; i++) idx2[done + i] = tmp[12 * i]; done += g; } free(tmp); } fclose(f);
    u32 *out = malloc(64L * N);
    #pragma omp parallel for schedule(dynamic, 16384)
    for (long i = 0; i < N; i++) { u64 p = in[5 * i]; u32 *o = out + 16 * i; u64 fa[16]; int ex[16];
        u64 rb = 0, rd = 0; for (u64 t = p; t; t >>= 1) rb = rb * 2 + (t & 1); for (u64 t = p; t; t /= 10) rd = rd * 10 + t % 10;
        u32 fl = mr(rb) | (mr(rd) << 1); static const int K[5] = {4,6,8,10,12}; for (int j = 0; j < 5; j++) fl |= mr(K[j] * p + 1) << (2 + j); o[0] = fl;
        o[1] = nroots(3, p); o[2] = nroots(4, p); o[3] = nroots(5, p);
        int k = factor(p - 1, fa, ex);
        o[4] = index_of(5, p, fa, k); o[5] = index_of(7, p, fa, k); o[6] = index_of(10, p, fa, k);
        u32 mp = 0, mn = 0; for (int e = 3; e <= 20; e++) { if (mr(p + (1ULL << e))) mp |= 1u << e; if ((1ULL << e) < p && mr(p - (1ULL << e))) mn |= 1u << e; } o[7] = mp; o[8] = mn;
        u64 g = 2; for (;; g++) { int ok = 1; for (int j = 0; j < k; j++) if (pw(g, (p - 1) / fa[j], p) == 1) { ok = 0; break; } if (ok) break; }
        o[11] = (u32)fq(p, g);
        u32 tau = 1; for (int j = 0; j < k; j++) tau *= ex[j] + 1; o[12] = tau; o[14] = k >= 2 ? (u32)fa[k - 2] : 1;
        u64 ord = (p - 1) / idx2[i]; u64 fo[16]; int eo[16]; int ko = factor(ord, fo, eo); o[15] = ko | ((ko == 1 && eo[0] == 1) ? 256 : 0);
        k = factor(p + 1, fa, ex); tau = 1; for (int j = 0; j < k; j++) tau *= ex[j] + 1; o[13] = tau;
        int r5 = p % 5; u64 n = (r5 == 1 || r5 == 4) ? p - 1 : p + 1; if (n == p - 1) k = factor(n, fa, ex);
        u64 z = n; for (int j = 0; j < k; j++) while (z % fa[j] == 0) { u64 a, b; fibpair(z / fa[j], p, &a, &b); if (a == 0) z /= fa[j]; else break; }
        o[9] = n / z; o[10] = pellq(p);
    }
    f = fopen("data/feat3.u32", "wb"); fwrite(out, 64, N, f); fclose(f); return 0; }
