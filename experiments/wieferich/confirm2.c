// Second pre-registered held-out pass (cells fixed from the second exploration round before reading the file):
//  A: H73  p = 7 mod 8 and floor(50 * (2^((p+1)/4) mod p) / p) == 3      (exploration z = -4.35)
//  B: H91  floor(50 * (2^(2^8) mod p) / p) == 49                          (exploration z = -3.07)
//  C: H64  base-12 digit sum of p == 75                                   (exploration z = +3.15)
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <omp.h>
typedef uint64_t u64; typedef unsigned __int128 u128;
static u64 pw(u64 b, u64 e, u64 n){ u64 r = 1; while (e) { if (e & 1) r = (u128)r * b % n; b = (u128)b * b % n; e >>= 1; } return r; }
int main(){ FILE *f = fopen("data/heldout.u64", "rb"); fseek(f, 0, SEEK_END); long N = ftell(f) / 16; rewind(f);
    double n[3] = {0}, ob[3] = {0}, ex[3] = {0}, va[3] = {0}; const long CH = 1 << 22; u64 *buf = malloc(16 * CH);
    for (long s = 0; s < N; s += CH) { long m = fread(buf, 16, CH, f);
        #pragma omp parallel for reduction(+:n[:3],ob[:3],ex[:3],va[:3])
        for (long i = 0; i < m; i++) { u64 p = buf[2 * i], q = buf[2 * i + 1]; u64 c = (p + 99) / 100; int nr = (q < c) || (p - q < c); double pi = (2.0 * c - 1) / p;
            int in[3]; in[0] = (p & 7) == 7 && (u64)((u128)pw(2, (p + 1) / 4, p) * 50 / p) == 3;
            u64 x = 2; for (int k = 0; k < 8; k++) x = (u128)x * x % p; in[1] = (u64)((u128)x * 50 / p) == 49;
            int ds = 0; for (u64 t = p; t; t /= 12) ds += t % 12; in[2] = ds == 75;
            for (int j = 0; j < 3; j++) if (in[j]) { n[j]++; ob[j] += nr; ex[j] += pi; va[j] += pi * (1 - pi); } } }
    const char *nm[3] = {"H73 sqrt2 bin3 (p=7 mod 8)", "H91 2^(2^8) bin49", "H64 base-12 digit sum 75"}; double ze[3] = {-4.35, -3.07, 3.15};
    printf("[\n"); for (int j = 0; j < 3; j++) printf(" {\"cell\": \"%s\", \"z_explore\": %.2f, \"n\": %.0f, \"obs\": %.0f, \"exp\": %.1f, \"z_heldout\": %.2f}%s\n", nm[j], ze[j], n[j], ob[j], ex[j], (ob[j] - ex[j]) / sqrt(va[j]), j < 2 ? "," : "");
    printf("]\n"); return 0; }
