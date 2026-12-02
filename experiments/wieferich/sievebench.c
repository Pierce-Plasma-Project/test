#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#include <math.h>
typedef uint64_t u64;
int main(){ u64 LO = 9000000001ULL, HI = 9200000001ULL; u64 sq = 100001; char *sm = calloc(sq + 1, 1); int nb = 0; uint32_t *bp = malloc(4 * sq);
    for (u64 i = 3; i <= sq; i += 2) if (!sm[i]) { bp[nb++] = i; for (u64 j = i * i; j <= sq; j += 2 * i) sm[j] = 1; }
    for (int lim = 0; lim < 4; lim++) { u64 B = (u64[]){1000, 10000, 31623, 100000}[lim];
        struct timespec a, b; clock_gettime(CLOCK_MONOTONIC, &a); const u64 SEG = 1 << 20; char *sv = malloc(SEG); u64 surv = 0, tot = 0;
        for (u64 s = LO; s < HI; s += 2 * SEG) { u64 n = SEG; if (s + 2 * n > HI) n = (HI - s + 1) / 2; memset(sv, 0, n); tot += n;
            for (int k = 0; k < nb && bp[k] <= B; k++) { u64 q = bp[k]; u64 st = (s + q - 1) / q * q; if (!(st & 1)) st += q; for (u64 j = (st - s) / 2; j < n; j += q) sv[j] = 1; }
            for (u64 j = 0; j < n; j++) surv += !sv[j]; }
        clock_gettime(CLOCK_MONOTONIC, &b); double t = b.tv_sec - a.tv_sec + 1e-9 * (b.tv_nsec - a.tv_nsec);
        printf("sieve to %6llu: %.2f ns per odd candidate, survivors %.4f of odds\n", (unsigned long long)B, t / tot * 1e9, (double)surv / tot); free(sv); }
    return 0; }
