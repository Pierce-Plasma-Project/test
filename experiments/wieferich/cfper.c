// Period length of the continued fraction of sqrt(p) for primes in data/explore.u32 with p < LIMIT.  Output data/cfper.u32 (one uint32 per prime).
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <omp.h>
int main(int argc, char **argv){ uint32_t L = atol(argv[1]); FILE *f = fopen("data/explore.u32", "rb"); fseek(f, 0, SEEK_END); long N = ftell(f) / 20; rewind(f);
    uint32_t *in = malloc(20L * N); if (fread(in, 20, N, f) != (size_t)N) return 1; fclose(f); long M = 0; while (M < N && in[5 * M] < L) M++;
    uint32_t *out = malloc(4L * M);
    #pragma omp parallel for schedule(dynamic, 4096)
    for (long i = 0; i < M; i++) { uint64_t p = in[5 * i], a0 = (uint64_t)sqrt((double)p); while (a0 * a0 > p) a0--; while ((a0 + 1) * (a0 + 1) <= p) a0++;
        uint64_t m = 0, d = 1, a = a0; uint32_t len = 0; do { m = d * a - m; d = (p - m * m) / d; a = (a0 + m) / d; len++; } while (a != 2 * a0); out[i] = len; }
    f = fopen("data/cfper.u32", "wb"); fwrite(out, 4, M, f); fclose(f); fprintf(stderr, "%ld primes\n", M); return 0; }
