// More features for primes in data/explore.u32.  Output data/feat2.u32, 4 x uint32 per prime:
//  0 lpr  = least primitive root        1 idx3 = (p-1)/ord_p(3)
//  2 pell = N/ord(1+sqrt2) with N = p-1 if (2/p)=1 else 2(p+1)   3 c2 = 1 if 2p-1 is prime
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <omp.h>
typedef uint64_t u64; typedef uint32_t u32;
static u32 sp[4000]; static int nsp;
static inline u64 pw(u64 b, u64 e, u64 p){ u64 r = 1; b %= p; while (e) { if (e & 1) r = r * b % p; b = b * b % p; e >>= 1; } return r; }
static int factor(u64 n, u64 *f){ int k = 0;
    for (int i = 0; i < nsp && (u64)sp[i]*sp[i] <= n; i++) if (n % sp[i] == 0) { f[k++] = sp[i]; while (n % sp[i] == 0) n /= sp[i]; }
    if (n > 1) f[k++] = n; return k; }
static int isone_eps(u64 e, u64 p){ // (1+sqrt2)^e == 1 in F_p[sqrt2]
    u64 rx = 1, ry = 0, bx = 1, by = 1;
    while (e) { if (e & 1) { u64 t = (rx * bx + 2 * (ry * by % p)) % p; ry = (rx * by + ry * bx) % p; rx = t; }
        u64 t = (bx * bx + 2 * (by * by % p)) % p; by = 2 * bx % p * by % p; bx = t; e >>= 1; }
    return rx == 1 && ry == 0; }
static int mr(u64 n){ u64 d = n - 1; int s = 0; while (!(d & 1)) { d >>= 1; s++; }
    static const u64 B[4] = {2,3,5,7};
    for (int i = 0; i < 4; i++) { u64 x = pw(B[i], d, n); if (x == 1 || x == n - 1) continue; int ok = 0;
        for (int r = 1; r < s; r++) { x = x * x % n; if (x == n - 1) { ok = 1; break; } } if (!ok) return 0; }
    return 1; }
int main(){
    for (u32 i = 2; i < 47000; i++) { int ok = 1; for (u32 j = 2; j * j <= i; j++) if (i % j == 0) { ok = 0; break; } if (ok && nsp < 4000) sp[nsp++] = i; }
    FILE *f = fopen("data/explore.u32", "rb"); fseek(f, 0, SEEK_END); long N = ftell(f) / 20; rewind(f);
    u32 *in = malloc(20L * N); if (fread(in, 20, N, f) != (size_t)N) return 1; fclose(f);
    u32 *out = malloc(16L * N);
    #pragma omp parallel for schedule(dynamic, 65536)
    for (long i = 0; i < N; i++) { u64 p = in[5 * i]; u32 *o = out + 4 * i; u64 fa[16];
        int k = factor(p - 1, fa);
        u64 g = 2; for (;; g++) { int ok = 1; for (int j = 0; j < k; j++) if (pw(g, (p - 1) / fa[j], p) == 1) { ok = 0; break; } if (ok) break; }
        o[0] = g;
        u64 ord = p - 1; for (int j = 0; j < k; j++) while (ord % fa[j] == 0 && pw(3, ord / fa[j], p) == 1) ord /= fa[j];
        o[1] = (p - 1) / ord;
        int r8 = p & 7; u64 Nn = (r8 == 1 || r8 == 7) ? p - 1 : 2 * (p + 1);
        k = factor(Nn, fa); ord = Nn; for (int j = 0; j < k; j++) while (ord % fa[j] == 0 && isone_eps(ord / fa[j], p)) ord /= fa[j];
        o[2] = Nn / ord;
        o[3] = mr(2 * p - 1);
    }
    f = fopen("data/feat2.u32", "wb"); fwrite(out, 16, N, f); fclose(f); return 0; }
