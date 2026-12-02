// Class numbers h(-p) for primes p = 3 mod 4, 7 <= p < LIMIT.  Output text: p h
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>
int main(int argc, char **argv){ long L = atol(argv[1]); char *s = calloc(L, 1); 
    for (long i = 2; i * i < L; i++) if (!s[i]) for (long j = i * i; j < L; j += i) s[j] = 1;
    long *ps = malloc(sizeof(long) * L / 8); long n = 0; for (long p = 7; p < L; p += 4) if (!s[p]) ps[n++] = p;
    int *h = malloc(sizeof(int) * n);
    #pragma omp parallel
    { char *qr = malloc(L);
      #pragma omp for schedule(dynamic, 64)
      for (long i = n - 1; i >= 0; i--) { long p = ps[i]; memset(qr, 0, p); long sq = 0, half = (p - 1) / 2;
        for (long a = 1; a <= half; a++) { sq += 2 * a - 1; while (sq >= p) sq -= p; qr[sq] = 1; }
        long S = 0; for (long a = 1; a <= half; a++) S += qr[a] ? 1 : -1;
        h[i] = (p % 8 == 7) ? S : S / 3; }
      free(qr); }
    for (long i = 0; i < n; i++) printf("%ld %d\n", ps[i], h[i]); return 0; }
