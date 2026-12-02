// Fermat-quotient generator.  q_g(p) = (g^(p-1) - 1)/p mod p  for odd primes p in [LO,HI), 11 <= p < 2^34.
// Arithmetic mod p^2 in the split form x = a + b*p (a,b < p) with Barrett reduction mod p.
// usage: gen LO HI OUTPREFIX NCHUNKS FMT
//   FMT=4 : records of 5 x uint32  (p, q2, q3, q5, q7)       (requires HI <= 2^32)
//   FMT=1 : records of 2 x uint64  (p, q2)
// Chunks are written to OUTPREFIX.%04d ; concatenate in order.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <omp.h>
typedef uint64_t u64; typedef unsigned __int128 u128;

static inline u64 divmod(u128 x, u64 p, u128 m, u64 *rem){ // x < 2^70
    u64 q = (u64)((((x >> 32) * m)) >> 38);
    u128 r = x - (u128)q * p;
    while (r >= p) { r -= p; q++; }
    *rem = (u64)r; return q;
}
u64 fq(u64 p, u64 g){
    u128 m = (((u128)1) << 70) / p;
    u64 e = p - 1, a = 1, b = 0, hi, lo, t;
    for (int i = 63 - __builtin_clzll(e); i >= 0; i--) {
        hi = divmod((u128)a * a, p, m, &lo);
        divmod((u128)2 * a * b + hi, p, m, &t);
        a = lo; b = t;
        if ((e >> i) & 1) {
            hi = divmod((u128)a * g, p, m, &lo);
            divmod((u128)b * g + hi, p, m, &t);
            a = lo; b = t;
        }
    }
    if (a != 1) { fprintf(stderr, "non-prime or error p=%llu g=%llu\n", (unsigned long long)p, (unsigned long long)g); exit(1); }
    return b;
}
#ifndef NOMAIN
int main(int argc, char **argv){
    if (argc < 6) { fprintf(stderr, "usage\n"); return 1; }
    u64 LO = strtoull(argv[1],0,10), HI = strtoull(argv[2],0,10);
    const char *pre = argv[3]; int nch = atoi(argv[4]); int fmt = atoi(argv[5]);
    if (LO < 11) LO = 11;
    u64 sq = (u64)sqrt((double)HI) + 2;
    char *sm = calloc(sq + 1, 1); int nb = 0; uint32_t *bp = malloc(sizeof(uint32_t) * (sq/2 + 10));
    for (u64 i = 3; i <= sq; i += 2) if (!sm[i]) { bp[nb++] = i; for (u64 j = i*i; j <= sq; j += 2*i) sm[j] = 1; }
    u64 total = 0;
    #pragma omp parallel for schedule(dynamic,1) reduction(+:total)
    for (int c = 0; c < nch; c++) {
        u64 lo = LO + (HI - LO) / nch * c, hi = (c == nch-1) ? HI : LO + (HI - LO) / nch * (c+1);
        lo |= 1; 
        char fn[512]; snprintf(fn, sizeof fn, "%s.%04d", pre, c);
        FILE *f = fopen(fn, "wb"); if (!f) { perror(fn); exit(1); }
        const u64 SEG = 1 << 20; // odds per segment
        char *sv = malloc(SEG);
        for (u64 s = lo; s < hi; s += 2*SEG) {
            u64 n = SEG; if (s + 2*n > hi) n = (hi - s + 1) / 2;
            memset(sv, 0, n);
            u64 top = s + 2*n;
            for (int k = 0; k < nb; k++) {
                u64 q = bp[k]; if (q*q >= top) break;
                u64 st = (s + q - 1) / q * q; if (st < q*q) st = q*q; if (!(st & 1)) st += q;
                for (u64 j = (st - s) / 2; j < n; j += q) sv[j] = 1;
            }
            for (u64 j = 0; j < n; j++) if (!sv[j]) {
                u64 p = s + 2*j; if (p >= hi) break;
                if (fmt == 4) { uint32_t r[5] = { p, fq(p,2), fq(p,3), fq(p,5), fq(p,7) }; fwrite(r, 4, 5, f); }
                else { u64 r[2] = { p, fq(p,2) }; fwrite(r, 8, 2, f); }
                total++;
            }
        }
        free(sv); fclose(f);
    }
    fprintf(stderr, "primes: %llu\n", (unsigned long long)total);
    return 0;
}
#endif
