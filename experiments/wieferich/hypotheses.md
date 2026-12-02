# Hypothesis log: structural filters for the Wieferich search

Exploration set: all 50,847,530 primes 11 <= p < 10^9. Statistic: near miss = |q(p)|/p < 0.01 with q(p) = (2^(p-1)-1)/p mod p taken in (-p/2, p/2). Null model: q(p) uniform on {0..p-1}, exact per-prime probability (2*ceil(p/100)-1)/p. Each hypothesis splits the primes into cells; z = (observed - expected)/sd per cell. A usable filter needs a cell with a near-miss **deficit**, i.e. a large negative z.

- Hypotheses tested: **61** (plus H00 calibration). Cells tested in total: **2409**.
- Bonferroni: a corrected z > 5 over 2409 tests needs a raw |z| > **6.33**.
- Most negative cell: z = -2.98. Most positive cell: z = +3.50. Cells beyond the threshold: **0**.
- Verdict column: FAIL = no cell reaches the threshold (no evidence of structure).

| ID | Hypothesis | Test (cells) | Cells | min z (cell) | max z (cell) | chi2/df | Cost of the feature | Verdict |
|---|---|---|---|---|---|---|---|---|
| H00 | calibration: all primes / 20 slices of p | Sanity check of the null model: overall near-miss count and 20 consecutive blocks of primes. | 21 | -1.44 (slice18) | +1.77 (slice8) | 0.84 | - | calibration OK |
| H01 | base-3 digit sum of p | Cell = sum of ternary digits of p. | 13 | -1.71 (s21) | +2.93 (s19) | 1.51 | O(log p) | FAIL |
| H02 | base-10 digit sum of p | Cell = sum of decimal digits of p. | 42 | -1.92 (s34) | +2.27 (s16) | 1.09 | O(log p) | FAIL |
| H03 | base-5 digit sum of p | Cell = sum of base-5 digits of p. | 19 | -2.26 (s35) | +1.91 (s13) | 1.12 | O(log p) | FAIL |
| H04 | base-7 and base-11 digit sums of p | Cells = digit sum in base 7; digit sum in base 11. | 42 | -2.66 (b11s21) | +1.90 (b11s33) | 1.02 | O(log p) | FAIL |
| H05 | position of p inside its binade | Cell = floor(64*frac(log2 p)): closeness of p to a power of two from above/below. | 64 | -1.82 (bin48) | +1.80 (bin63) | 0.78 | O(1) | FAIL |
| H06 | high bits 20..29 of p | Cell = value of bit k of p (primes with p >= 2^(k+1) only), k = 20..29. | 18 | -1.04 (bit28=1) | +1.33 (bit23=0) | 0.50 | O(1) | FAIL |
| H07 | longest run of 1s in binary p | Cell = length of the longest block of consecutive 1 bits. | 16 | -1.86 (r14) | +2.16 (r9) | 1.29 | O(1) | FAIL |
| H08 | longest run of 0s in binary p | Cell = length of the longest block of consecutive 0 bits. | 16 | -1.48 (r15) | +0.85 (r2) | 0.61 | O(1) | FAIL |
| H09 | popcount of 3p | Cell = binary weight of 3p. | 21 | -2.13 (w9) | +1.84 (w8) | 1.23 | O(1) | FAIL |
| H10 | popcount of p^2 | Cell = binary weight of p^2 (2-adic expansion of the modulus actually used). | 31 | -1.65 (w42) | +2.07 (w41) | 0.80 | O(1) | FAIL |
| H11 | palindromic p in base 2 / base 10 / base 3 | Cell 1 = p is a palindrome in the given base (cell 0 = not). | 4 | -1.14 (dec_pal1) | +0.29 (dec_pal0) | 0.38 | O(log p) | FAIL |
| H12 | popcount of p^-1 mod 2^32 | Cell = binary weight of the 2-adic inverse of p truncated to 32 bits. | 22 | -1.66 (w18) | +3.22 (w19) | 1.25 | O(1) | FAIL |
| H13 | bits 20..31 of p^-1 mod 2^32 | Cell = value of bit k of the 2-adic inverse of p, k = 20..31. | 24 | -1.83 (bit21=0) | +2.22 (bit21=1) | 0.93 | O(1) | FAIL |
| H14 | number of bit transitions in binary p | Cell = popcount(p xor p>>1). | 11 | -0.78 (t9) | +0.92 (t7) | 0.25 | O(1) | FAIL |
| H15 | NAF (signed binary) weight of p | Cell = number of nonzero digits in the non-adjacent form of p; low weight = p is a short sum of +-2^k. | 12 | -1.72 (w11) | +1.98 (w10) | 1.17 | O(log p) | FAIL |
| H16 | fractional part of sqrt(p) | Cell = floor(50*frac(sqrt p)). | 50 | -1.93 (bin49) | +1.82 (bin27) | 0.85 | O(1) | FAIL |
| H17 | fractional part of cbrt(p) | Cell = floor(50*frac(p^(1/3))). | 50 | -2.18 (bin18) | +2.07 (bin1) | 0.77 | O(1) | FAIL |
| H18 | p = n^2 + k or n^2 - k with small k | Cell = k for p = n^2+k (2<=k<=40) and for p = n^2-k (k<=40); k=1 (x^2+1) was already ruled out. | 61 | -1.76 (minus3) | +3.07 (minus14) | 1.06 | O(1) | FAIL |
| H19 | Zeckendorf weight of p | Cell = number of Fibonacci numbers in the Zeckendorf representation of p. | 16 | -2.28 (w18) | +1.59 (w8) | 0.99 | O(log p) | FAIL |
| H20 | factorial-base digit sum of p | Cell = digit sum of p in the factorial number system. | 51 | -2.03 (s29) | +2.35 (s45) | 1.01 | O(log p) | FAIL |
| H21 | residue classes mod primes 521..1097 | One chi-square over residue classes per prime modulus m (521 <= m < 1100), converted to a z-score (Wilson-Hilferty). Positive z = heterogeneity. Extends the ruled-out 3..512 range. _Note: z is a heterogeneity statistic, not a signed deficit._ | 87 | -2.34 (mod1093) | +2.51 (mod557) | 0.93 | O(1) | FAIL |
| H22 | gap to the next prime | Cell = (next prime - p)/2, capped at 60. | 60 | -1.90 (g28) | +3.24 (g18) | 1.05 | free (sieve) | FAIL |
| H23 | gap to the previous prime | Cell = (p - previous prime)/2, capped at 60. | 60 | -2.05 (g32) | +1.92 (g2) | 0.76 | free (sieve) | FAIL |
| H24 | isolated primes / primes in tight clusters | Cell 1 = both neighbouring gaps >= 60; cell 2 = both gaps <= 6; cell 0 = neither. | 3 | -0.95 (c1) | +0.45 (c2) | 0.39 | free (sieve) | FAIL |
| H25 | balanced primes; gap ratio | Cell = sign of (next gap - previous gap): 0 smaller, 1 equal (balanced prime), 2 larger. | 3 | -0.65 (c1) | +0.38 (c0) | 0.20 | free (sieve) | FAIL |
| H26 | prime index n mod m, m = 2..16 | Cell = n mod m where p is the n-th prime. | 135 | -1.87 (n%9=5) | +2.20 (n%12=6) | 0.76 | free (sieve) | FAIL |
| H27 | serial dependence on the previous prime | Cell = previous prime was a near miss (0/1); and cell = floor(50*q(p_prev)/p_prev). Would enable cross-prime prediction. | 52 | -2.32 (prevbin48) | +1.77 (prevbin25) | 0.96 | free if previous prime tested | FAIL |
| H28 | omega(p-1) | Cell = number of distinct prime factors of p-1. | 7 | -1.27 (w8) | +1.27 (w4) | 1.07 | needs factoring p-1 | FAIL |
| H29 | smoothness of p-1 | Cell = floor(25*log P+(p-1)/log p), P+ = largest prime factor (extends the ruled-out 13-smooth test to every smoothness level). | 22 | -1.67 (u20) | +1.70 (u11) | 0.91 | needs factoring p-1 | FAIL |
| H30 | omega(p+1) | Cell = number of distinct prime factors of p+1. | 7 | -1.21 (w6) | +0.92 (w4) | 0.50 | needs factoring p+1 | FAIL |
| H31 | smoothness of p+1 | Cell = floor(25*log P+(p+1)/log p). | 22 | -1.62 (u5) | +2.09 (u20) | 0.90 | needs factoring p+1 | FAIL |
| H32 | (p+1)/2 prime; 2p-1 prime | Cell 1 = (p+1)/2 is prime; cell 1 = 2p-1 is prime (Cunningham chains of the second kind; Sophie Germain/safe already ruled out). | 4 | -0.30 (halfp1prime=1) | +0.35 (2p-1prime=0) | 0.10 | one extra sieve lookup | FAIL |
| H33 | odd square factors of p-1 / p+1 | Cell 1 = p-1 (resp. p+1) is divisible by the square of an odd prime. | 4 | -0.50 (p+1:0) | +1.42 (p+1:1) | 0.60 | needs factoring | FAIL |
| H34 | exact index of 2, [F_p^*:<2>] | Cell = index (p-1)/ord_p(2) for index <= 100, one pooled cell for larger. | 99 | -2.74 (i65) | +3.50 (i18) | 1.20 | needs factoring p-1 + several modexps mod p | FAIL |
| H35 | 2 is an l-th power residue, l = 8..32 | Among p = 1 mod l: cell 1 = 2 is an l-th power residue (l = 8,9,11,13,16,17,19,23,25,27,29,31,32; l = 3,4,5,7 already ruled out). | 26 | -1.23 (31th-power:1) | +2.48 (19th-power:1) | 1.06 | one modexp mod p | FAIL |
| H36 | size of the index of 2 | Cell = floor(20*log(index)/log p): how short the orbit of 2 is (the exact exclusion ord < 2 log2 p is the extreme end). | 11 | -0.63 (s1) | +1.73 (s2) | 0.67 | as H34 | FAIL |
| H37 | 2-adic valuation of ord_p(2) | Cell = v2(ord_p(2)); 0 = odd order. | 13 | -1.70 (v11) | +1.06 (v8) | 0.69 | v2(p-1) squarings mod p | FAIL |
| H38 | popcount of ord_p(2) | Cell = binary weight of ord_p(2). | 21 | -1.28 (w4) | +1.52 (w20) | 0.43 | as H34 | FAIL |
| H39 | ord_p(2) mod 3, 5, 7, 9, 11 | Cell = ord_p(2) mod m. | 35 | -1.53 (ord%9=2) | +2.05 (ord%9=7) | 0.77 | as H34 | FAIL |
| H40 | least primitive root of p | Cell = least primitive root g(p), pooled above 40. | 30 | -2.24 (g39) | +1.72 (g29) | 0.93 | needs factoring p-1 | FAIL |
| H41 | index of 3 and its relation to the index of 2 | Cells: index of 3 (pooled above 32); idx2 == idx3; gcd(idx2, idx3) pooled above 12. | 48 | -1.35 (gcd=11) | +1.60 (gcd=8) | 0.51 | as H34 | FAIL |
| H42 | index of the unit 1+sqrt2 (Pell analogue) | Cell = N/ord(1+sqrt2) in F_p[sqrt2], N = p-1 or 2(p+1), pooled above 32. | 33 | -1.27 (i26) | +2.12 (i16) | 0.67 | needs factoring p+-1 | FAIL |
| H43 | p = a^2+b^2: a mod 16, b mod 64 | p = 1 mod 4, a odd, b even. Cells: a mod 16; b mod 64 (b mod 8 fixes the quartic character of 2, already ruled out; this goes two bits deeper). | 40 | -1.60 (b%64=50) | +3.01 (b%64=10) | 0.85 | Cornacchia, ~1 modexp mod p | FAIL |
| H44 | p = a^2+b^2: argument of the Gaussian prime | Cell = floor(32*a/sqrt p). | 32 | -1.15 (t0) | +1.70 (t30) | 0.65 | as H43 | FAIL |
| H45 | p = a^2+b^2: a, b mod 3, 5, 7 | Cells: a mod m and b mod m for m = 3, 5, 7. | 30 | -1.79 (a%7=6) | +2.90 (b%3=2) | 1.10 | as H43 | FAIL |
| H46 | p = a^2+b^2 with a small component | Cell = min(a,b) for min(a,b) <= 200 (min = 1 is the ruled-out x^2+1 family). | 199 | -2.98 (min76) | +2.87 (min172) | 1.07 | as H43 | FAIL |
| H47 | p = x^2+2y^2 | p = 1,3 mod 8. Cells: x mod 16; floor(32*x/sqrt p). | 40 | -2.08 (t18) | +1.88 (t15) | 0.94 | Cornacchia | FAIL |
| H48 | p = x^2+3y^2 | p = 1 mod 3. Cells: x mod 16; x mod 9; floor(32*x/sqrt p). | 54 | -2.35 (x%16=12) | +1.42 (t13) | 0.62 | Cornacchia | FAIL |
| H49 | class number h(-p), p = 3 mod 4, p < 4e6 | Cells: h mod 3, 4, 5, 7; deciles of h/sqrt(p) (i.e. of L(1,chi_p)). Only 141,642 primes: low power. | 27 | -1.89 (h%7=6) | +2.14 (h%7=4) | 1.14 | O(sqrt p) or worse | FAIL |
| H50 | base-3 Fermat quotient (binned, non-linear) | Cells: floor(50*q_3(p)/p); and base-3 near miss yes/no. (Linear correlation with base 3 was ruled out; this checks any non-linear dependence.) | 52 | -2.68 (near3=1) | +2.09 (bin27) | 0.88 | one more exponentiation (not a saving) | FAIL |
| H51 | base-5 Fermat quotient (binned, non-linear) | Cells: floor(50*q_5(p)/p); and base-5 near miss yes/no. | 52 | -1.87 (bin32) | +1.87 (bin22) | 1.01 | one more exponentiation (not a saving) | FAIL |
| H52 | base-7 Fermat quotient (binned, non-linear) | Cells: floor(50*q_7(p)/p); and base-7 near miss yes/no. | 52 | -1.84 (bin34) | +2.72 (bin43) | 0.96 | one more exponentiation (not a saving) | FAIL |
| H53 | Fibonacci (Wall-Sun-Sun) quotient | Cells: floor(50*(F_{p-(5/p)}/p mod p)/p); Fibonacci near miss yes/no. | 52 | -2.10 (bin1) | +1.92 (bin23) | 0.98 | one Lucas chain mod p^2 (not a saving) | FAIL |
| H54 | number of other bases with a near miss | Cell = how many of bases 3, 5, 7, Fibonacci are near misses at p (0..4). | 4 | -1.86 (k1) | +0.82 (k2) | 1.29 | not a saving | FAIL |
| H55 | second p-adic digit of 2^(p-1) | p < 5e7. 2^(p-1) = 1 + q0 p + q1 p^2 mod p^3. Cells: floor(50*q1/p); q1 near miss yes/no. | 52 | -1.92 (bin38) | +2.40 (bin47) | 0.83 | more expensive than the test | FAIL |
| H56 | truncated harmonic sum H_K mod p, K = 16, 64, 256 | p < 1e8. Since H_{(p-1)/2} = -2 q_2(p) mod p, test whether the first K terms already carry information: cell = floor(50*(H_K mod p)/p). | 150 | -2.60 (H_16bin31) | +2.18 (H_16bin36) | 0.97 | O(K) mulmods | FAIL |
| H57 | near-divisors of 2^e - c with e just above log2 p | Feature = min_{L<=e<=L+20} |2^e mod p|/p (centred), L = bit length. Small values = p almost divides 2^e -+ c; the exact exclusion ord < 2 log2 p is the c = 1 end. Cells: 40 equal-population bins plus the lowest 0.1% tail. | 42 | -1.32 (q9) | +1.54 (q28) | 0.54 | O(1) | FAIL |
| H58 | continued fraction and low digits of q(p)/p | Structure of q itself versus uniform surrogates (last 20M primes for the CF part): CF length, largest partial quotient, second partial quotient given a near miss; q mod 2, 3, 16. A deviation would not be a filter but would break the random model. _Note: two-sample / multinomial z-scores, not near-miss cells._ | 27 | -1.87 (q%16=0) | +1.76 (q%16=15) | 0.70 | needs q (not a filter) | FAIL |
| H59 | combinations over many small moduli | Cells: 20 quantile bins of prod_{l<=97, l|p-1}(1-1/l) (proxy for phi(p-1)/(p-1)); same for p+1; number of l <= 97 with p a QR mod l; least l with p a non-residue mod l. | 63 | -1.55 (phi(p-1)5) | +2.00 (leastNR41) | 0.61 | O(1) with sieve data | FAIL |
| H60 | joint residue classes mod 30030, 2^16, 3^8, 5^5, 7^4 | One chi-square over all residue classes per modulus, as a z-score (Wilson-Hilferty). Tests interactions between the small moduli and joint low bits, beyond single moduli <= 512 and single bits. _Note: z is a heterogeneity statistic, not a signed deficit._ | 5 | -1.51 (mod 30030 (5760 classes)) | +1.06 (mod 7^4 (2058 classes)) | 0.81 | O(1) | FAIL |
| H61 | Collatz total stopping time of p | p < 1e8. Cell = floor(stopping time / 8). | 50 | -2.18 (t23) | +2.01 (t6) | 0.85 | O(100) ops | FAIL |

## Cost-reduction ideas (not pruning; logged separately)

These do not remove primes. They were measured on one CPU core of this container (Xeon 2.3 GHz, p near 10^10, split x = a + b*p arithmetic with Barrett reduction, `bench.c`, `sievebench.c`). **None was measured on an RTX 5090**: no GPU was available here.

| ID | Idea | Test | Result | Verdict |
|---|---|---|---|---|
| C1 | Start the chain from 2^(top bits of the exponent), a plain shift, instead of from 1 | `bench.c`, 2M primes, results compared with the baseline on 2M primes and 200k odd integers (0 disagreements) | 395-405 ns vs 421-427 ns: 4-8 % faster in two runs (5-6 of 33 squarings skipped; 6-7 of 63 for 64-bit p) | Small exact gain, if not already in the baseline |
| C2 | Two-stage test: Euler test mod p first (the `a` half), full test only for survivors | `bench.c` | Stage 1 costs 0.62 of a full test, and every prime needs both. Net gain only if fewer than 38 % of sieve survivors are prime, i.e. sieve bound below about 1.3e4 at p ~ 2^64 | Rejected (net loss at any sensible sieve depth) |
| C3 | Sieve depth tuning | `sievebench.c` | Sieving to sqrt(N) costs 1.67 ns per odd candidate against 427 ns per test. Sieving by a further prime q pays while c_test * e^-gamma / ln q > c_mark; on CPU that holds up to sqrt(N), so only primes should reach the test | Hardware-dependent tuning rule, not measured on GPU |
| C4 | Division-free Montgomery start for base 2: begin with the integer 2^(k-c) (image of 2^-c), square and halve, compare 2^(-(p-1)/2) with +-1; no R mod p^2 or R^2 mod p^2 per prime | `verify_noR.py`: 17,976 primes checked against Python `pow`, finds exactly 1093 and 3511 | Correct. Removes one 128-bit division per prime; speed not measured | Candidate, unmeasured |
| C5 | Shared squarings / cross-prime batching (one exponentiation modulo a product of p_i^2, or a remainder tree) | Analysis | Moduli and exponents both differ per prime. A chain modulo the product of k squares needs the same number of squarings on k-times longer numbers, so it costs at least k times more per squaring than k separate chains | Rejected |
| C6 | Batched modular inversion | Analysis | The test contains no modular inversion: -p^-1 mod 2^64 comes from 4-5 Newton multiplications and C4 removes the remaining division | Nothing to batch |
| C7 | Harmonic-sum identities (q_2 = -H_{(p-1)/2}/2 mod p and the shorter Glaisher/Lerch-type sums) as a replacement test | Analysis; truncated sums tested as H56 | Every exact identity has O(p) terms against O(log p) squarings; truncations carry no signal (H56) | Rejected |
| C8 | Exponent (p-1)/4 or smaller when 2 is a higher power residue | Analysis | The target becomes an unknown root of unity mod p^2; fixing it costs the squarings saved | Rejected |
