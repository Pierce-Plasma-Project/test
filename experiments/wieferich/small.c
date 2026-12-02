// O(p)-per-prime quantities for primes 11 <= p < LIMIT.  Text output: p ap wq s3h s2q gf
//  ap  = trace of Frobenius of the elliptic curve 11a3: y^2 + y = x^3 - x^2
//  wq  = Wilson quotient ((p-1)! + 1)/p mod p
//  s3h = sum_{k <= (p-1)/2} k^-3 mod p   (a multiple of the Bernoulli number B_{p-3} mod p; the k^-2 half sum vanishes)
//  s2q = sum_{k < p/4} k^-2 mod p        (linked to the Euler number E_{p-3})
//  gf  = ((p-1)/2)! mod p
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <omp.h>
typedef uint64_t u64;
int main(int argc, char **argv){ long L = atol(argv[1]); char *s = calloc(L, 1);
    for (long i = 2; i * i < L; i++) if (!s[i]) for (long j = i * i; j < L; j += i) s[j] = 1;
    long *ps = malloc(sizeof(long) * L / 4); long n = 0; for (long p = 11; p < L; p += 2) if (!s[p]) ps[n++] = p;
    long (*res)[5] = malloc(sizeof(long[5]) * n);
    #pragma omp parallel
    { char *qr = malloc(L); uint32_t *inv = malloc(4 * L);
      #pragma omp for schedule(dynamic, 64)
      for (long i = n - 1; i >= 0; i--) { u64 p = ps[i], M = p * p; memset(qr, 0, p); u64 sq = 0;
        for (u64 a = 1; a <= (p - 1) / 2; a++) { sq += 2 * a - 1; while (sq >= p) sq -= p; qr[sq] = 1; }
        long S = 0; for (u64 x = 0; x < p; x++) { u64 v = (4 * (x * x % p * x % p) + 4 * p - 4 * (x * x % p) + 1) % p; S += v == 0 ? 0 : (qr[v] ? 1 : -1); }
        u64 w = 1, gf = 1; for (u64 k = 2; k < p; k++) { w = w * k % M; if (k == (p - 1) / 2) gf = w % p; }
        inv[1] = 1; u64 s2h = 1, s2q = (p > 4) ? 1 : 0;
        for (u64 k = 2; k <= (p - 1) / 2; k++) { inv[k] = (u64)(p - p / k) * inv[p % k] % p; u64 t = (u64)inv[k] * inv[k] % p; s2h += t * inv[k] % p; if (4 * k < p) s2q += t; }
        res[i][0] = -S; res[i][1] = ((w + 1) / p) % p; res[i][2] = s2h % p; res[i][3] = s2q % p; res[i][4] = gf; }
      free(qr); free(inv); }
    for (long i = 0; i < n; i++) printf("%ld %ld %ld %ld %ld %ld\n", ps[i], res[i][0], res[i][1], res[i][2], res[i][3], res[i][4]); return 0; }
