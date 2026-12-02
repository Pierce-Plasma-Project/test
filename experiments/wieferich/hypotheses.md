# Hypothesis log: structural filters for the Wieferich search

Exploration set: all 50,847,530 primes 11 <= p < 10^9. Statistic: near miss = |q(p)|/p < 0.01 with q(p) = (2^(p-1)-1)/p mod p taken in (-p/2, p/2). Null model: q(p) uniform on {0..p-1}, exact per-prime probability (2*ceil(p/100)-1)/p. Each hypothesis splits the primes into cells; z = (observed - expected)/sd per cell. A usable filter needs a cell with a near-miss **deficit**, i.e. a large negative z.

- Hypotheses tested: **103** (plus H00 calibration). Cells tested in total: **4169**.
- Bonferroni: a corrected z > 5 over 4169 tests needs a raw |z| > **6.42**.
- Most negative cell: z = -4.35. Most positive cell: z = +3.50. Cells beyond the threshold: **0**.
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
| H62 | alternating binary digit sum of p | Cell = (ones in even positions) - (ones in odd positions) + 16 (only its residue mod 3 is a residue-class property). | 15 | -1.41 (d11) | +1.65 (d18) | 0.87 | O(1) | FAIL |
| H63 | adjacent 11 pairs in binary p; Rudin-Shapiro sign | Cells: number of positions with two consecutive 1 bits; its parity (Rudin-Shapiro sequence). | 23 | -1.65 (n11=3) | +1.74 (n11=6) | 0.64 | O(1) | FAIL |
| H64 | base-6 and base-12 digit sums of p | Cells: digit sum in base 6; digit sum in base 12. | 96 | -2.23 (b6s47) | +3.15 (b12s75) | 0.93 | O(log p) | FAIL |
| H65 | number of distinct digits of p (hex, decimal) | Cells: how many different hexadecimal digits occur in p; how many different decimal digits. | 13 | -0.93 (hex4) | +1.04 (dec4) | 0.28 | O(log p) | FAIL |
| H66 | reversal of p is prime (binary, decimal) | Cell 1 = the bit-reversal of p is prime; cell 1 = the decimal reversal of p is prime (emirps and palindromic primes). | 4 | +0.00 (binrev=0) | +0.70 (binrev=1) | 0.14 | one primality test | FAIL |
| H67 | p mod floor(sqrt p) | Cell = floor(50*(p mod s)/s), s = floor(sqrt p): a modulus that moves with p. | 50 | -2.25 (bin15) | +1.93 (bin5) | 0.70 | O(1) | FAIL |
| H68 | residue classes mod 2^k - 1 and 2^k + 1, k = 10..14 | One chi-square per modulus as a z-score. These are the moduli natural to base 2 (binary digit-block sums). _Note: z is a heterogeneity statistic, not a signed deficit._ | 10 | -1.19 (mod 2^13+1 (5460 classes)) | +1.19 (mod 2^11-1 (1936 classes)) | 0.36 | O(1) | FAIL |
| H69 | position of p inside its decade / power of 3 | Cells: floor(50*frac(log10 p)); floor(50*frac(log3 p)). | 100 | -2.57 (ter38) | +2.79 (dec20) | 0.92 | O(1) | FAIL |
| H70 | splitting of x^3 - x - 1 mod p | Cell = number of roots mod p (0, 1, 3): Frobenius class in the S3 field of discriminant -23, i.e. whether p is represented by x^2+xy+6y^2. A non-abelian condition, not a residue class. | 3 | -0.55 (roots=1) | +1.41 (roots=3) | 0.78 | ~1 modexp in F_p[x]/(f) | FAIL |
| H71 | splitting of x^4 - x - 1 and x^5 - x - 1 mod p | Cell = number of roots mod p (S4 and S5 Chebotarev classes). | 9 | -0.45 (quintic roots=3) | +1.26 (quartic roots=4) | 0.39 | ~1 modexp in F_p[x]/(f) | FAIL |
| H72 | Frobenius trace a_p of the elliptic curve 11a (p < 1e6) | Non-CM curve y^2+y = x^3-x^2. Cells: a_p mod 2, 3, 5; sign of a_p; 10 bins of a_p/(2 sqrt p) (Sato-Tate angle). Only 78,494 primes: low power. | 21 | -2.09 (ST5) | +2.06 (ST9) | 0.82 | O(p) here (Schoof in general) | FAIL |
| H73 | square root of 2 mod p | p = 7 mod 8. Cell = floor(50*r/p) with r = 2^((p+1)/4) mod p, the root that is itself a square. | 50 | -4.35 (bin3) | +2.04 (bin22) | 1.24 | one modexp mod p | FAIL |
| H74 | square root of -1 mod p | p = 1 mod 4. Cell = floor(50*i/(p/2)) with i the smaller root of x^2 = -1. | 50 | -1.62 (bin23) | +2.81 (bin18) | 1.03 | one modexp mod p | FAIL |
| H75 | primitive cube root of unity mod p | p = 1 mod 3. Cell = floor(50*w/(p/2)) with w the smaller root of x^2+x+1. | 50 | -3.04 (bin20) | +1.87 (bin28) | 1.19 | one modexp mod p | FAIL |
| H76 | index of 5, 7 and 10 | Cells: [F_p^*:<5>], [F_p^*:<7>], [F_p^*:<10>] (the last is (p-1)/decimal period of 1/p), each pooled above 32. | 96 | -2.06 (i5=20) | +1.86 (i10=22) | 0.72 | needs factoring p-1 | FAIL |
| H77 | Wilson quotient (p < 1e6) | w(p) = ((p-1)!+1)/p mod p. Cells: floor(20*value/p); near miss of that quantity yes/no. Low power (78,494 primes). | 22 | -1.84 (near=1) | +1.20 (bin14) | 0.70 | O(p) | FAIL |
| H78 | Bernoulli number B_{p-3} via sum k^-3 (p < 1e6) | sum_{k<=(p-1)/2} k^-3 mod p, a fixed multiple of B_{p-3} (Wolstenholme-type quantity). Cells: floor(20*value/p); near miss of that quantity yes/no. Low power (78,494 primes). | 22 | -1.62 (bin2) | +1.86 (bin15) | 0.86 | O(p) | FAIL |
| H79 | Euler number E_{p-3} via sum k^-2 (p < 1e6) | sum_{k<p/4} k^-2 mod p, a fixed multiple of E_{p-3}. Cells: floor(20*value/p); near miss of that quantity yes/no. Low power (78,494 primes). | 22 | -2.16 (bin6) | +2.27 (bin2) | 1.33 | O(p) | FAIL |
| H80 | cubic Jacobi sum: 4p = L^2 + 27M^2 | p = 1 mod 3. Cells: L mod 5, 7, 8; M mod 4, 5, 7 (L, M both even is the ruled-out cubic character of 2). | 36 | -2.11 (L%7=4) | +2.18 (L%8=7) | 0.98 | Cornacchia | FAIL |
| H81 | joint a^2+b^2 and x^2+2y^2 data (octic level) | p = 1 mod 8, p = a^2+b^2 = x^2+2y^2. Cell = (b/4 mod 8, y/2 mod 4): the combination that governs 8th and 16th power characters of 2. | 32 | -2.05 (c21) | +2.64 (c13) | 1.24 | two Cornacchia runs | FAIL |
| H82 | p +- 2^k prime, k = 3..20 | Cell 1 = p+2^k (resp. p-2^k) is prime; and the number of such k. Binary-adapted neighbours (twins and cousins were already covered). | 82 | -1.98 (count9) | +2.04 (p+2^7:1) | 0.52 | primality tests | FAIL |
| H83 | k*p + 1 prime for k = 4, 6, 8, 10, 12 | Cell 1 = k*p+1 is prime (generalised Sophie Germain; k = 2 was already ruled out). | 10 | -0.28 (6p+1=0) | +1.53 (6p+1=1) | 0.40 | one primality test | FAIL |
| H84 | Fibonacci entry point index | Cell = (p - (5/p))/z(p) where z(p) is the first n with p | F_n (index of the golden ratio), pooled above 32. | 33 | -2.40 (i27) | +1.88 (i33) | 0.88 | needs factoring p+-1 | FAIL |
| H85 | period of the continued fraction of sqrt(p) (p < 1e8) | Cells: 20 quantile bins of period/sqrt(p) (a proxy for the regulator of Q(sqrt p)); period mod 3; period mod 5. | 28 | -3.27 (q4) | +1.66 (q7) | 1.10 | O(sqrt p) | FAIL |
| H86 | Stern diatomic value s(p) | Number of hyperbinary representations of p-1. Cells: s(p) mod 2, mod 3, mod 5; 20 quantile bins of s(p). | 29 | -2.13 (q10) | +2.71 (q4) | 0.93 | O(log p) | FAIL |
| H87 | Pell quotient | P_{p-(2/p)}/p mod p for the Pell numbers (Wall-Sun-Sun analogue for 1+sqrt2). Cells: floor(50*value/p); near miss yes/no. | 52 | -1.43 (bin12) | +2.75 (bin2) | 0.80 | one more exponentiation (not a saving) | FAIL |
| H88 | Fermat quotient to the base of the least primitive root g (g != 2) | q_g(p) with g the least primitive root, restricted to primes with g != 2 (for g = 2 it is q_2 itself, a trivial identity). Cells: floor(50*value/p); near miss yes/no. | 52 | -1.86 (bin41) | +2.09 (bin10) | 0.90 | one more exponentiation (not a saving) | FAIL |
| H89 | number of divisors of p-1 and of p+1 | Cell = d(p-1); cell = d(p+1) (values with enough primes). | 136 | -2.41 (d(p-1)=100) | +2.16 (d(p+1)=16) | 0.83 | needs factoring | FAIL |
| H90 | second largest prime factor of p-1 | Cell = floor(25*log P2/log p), P2 = second largest distinct prime factor of p-1 (0 if none). | 13 | -1.44 (u11) | +0.97 (u8) | 0.62 | needs factoring p-1 | FAIL |
| H91 | partial chain 2^(2^k) mod p, k = 6, 8, 10 | A truncated version of the test itself: cell = floor(50*(2^(2^k) mod p)/p). Would be a cheaper pre-test. | 150 | -3.07 (2^(2^8):49) | +2.37 (2^(2^8):27) | 1.10 | k squarings mod p | FAIL |
| H92 | Montgomery constants of p | Cells: top 6 bits of p^-1 mod 2^32 taken jointly (64 cells); floor(50*(2^-32 mod p)/p). | 114 | -2.32 (Rinv16) | +2.94 (ninv_top6=52) | 1.01 | already computed by the baseline | FAIL |
| H93 | second difference of consecutive primes | Cell = (next gap - previous gap)/2 clipped to [-20, 20]. | 41 | -2.70 (d33) | +2.88 (d28) | 1.42 | free (sieve) | FAIL |
| H94 | joint (previous gap, next gap) constellations | Cell = (previous gap, next gap) for both gaps <= 12: triplets, quadruplet members and similar patterns. | 28 | -1.77 (pat64) | +2.82 (pat24) | 1.13 | free (sieve) | FAIL |
| H95 | local prime density | Cell = number of primes in (p-500, p+500). | 55 | -2.54 (n48) | +1.63 (n84) | 0.79 | free (sieve) | FAIL |
| H96 | values of the class-number-one polynomials n^2+n+A | p = n^2+n+A for A = 1, 2, 3, 5, 11, 17, 41 (4p - D a square, D = 3..163), including the Euler polynomial. | 6 | -1.93 (n^2+n+3:1) | +0.86 (n^2+n+1:1) | 1.53 | O(1) | FAIL |
| H97 | omega(ord_p(2)); ord_p(2) prime | Cells: number of distinct prime factors of ord_p(2); ord_p(2) prime yes/no (p is then a divisor of a Mersenne number with prime exponent). | 10 | -3.15 (w8) | +1.45 (w7) | 2.51 | needs ord_p(2) | FAIL |
| H98 | continued fraction of p/2^L | L = bit length of p. Cells: length of the continued fraction of p/2^L; largest partial quotient (capped at 60). | 82 | -1.53 (maxpq54) | +1.83 (maxpq34) | 0.61 | O(log p) | FAIL |
| H99 | partial Lucas-Lehmer chain s_k mod p | s_0 = 4, s_{k+1} = s_k^2 - 2 (powers of 2+sqrt3). Cell = floor(50*s_k/p) for k = 6, 12. | 100 | -2.39 (s_12:41) | +2.44 (s_12:18) | 1.05 | k squarings mod p | FAIL |
| H100 | sign of ((p-1)/2)! mod p (p = 3 mod 4, p < 1e6) | Cell 1 = ((p-1)/2)! = +1 mod p, cell 0 = -1 (Mordell: decided by the class number h(-p) mod 4). Low power. | 2 | -0.87 (plus=1) | -0.58 (plus=0) | 0.55 | O(p) / class number | FAIL |
| H101 | Jacobi symbol of p modulo composite Mersenne numbers | Cell = Jacobi symbol (p | 2^k - 1) for k = 11, 23, 29, 37 (prime factors up to 6e8, far beyond the residue range already examined). | 8 | -0.77 ((p|2^29-1)=0) | +1.17 ((p|2^29-1)=1) | 0.46 | O(log p) | FAIL |
| H102 | gradient-boosted model on all 94 filter-type features | LightGBM (300 trees) trained on p < 7e8 to predict near misses from bits, residues, gaps, orders/indices, factor structure, quadratic forms, splitting types; scored on 3M unseen primes in [7e8, 1e9). Cells: validation AUC against 0.5; near-miss rate among the lowest-scored 1 %, 10 %, 50 %. _Note: out-of-sample within the exploration range; catches feature interactions that single-feature cells cannot._ | 4 | -1.59 (lowest-scored 50%) | +1.53 (lowest-scored 1%) | 1.43 | most features cost more than the test | FAIL |
| H103 | q(p) equal to a small rational a/m mod p | Primes 1e6 <= p < 1e10 (454974013). Count of primes with |m*q(p) mod p| <= 100 for some m <= 32, against uniform surrogates on the same primes. A family with a closed-form quotient (the source of every proved exclusion) would show up as an excess. _Note: two-sample Poisson z; uses both ranges, cell fixed in advance._ | 1 | -0.47 (observed vs surrogate) | -0.47 (observed vs surrogate) | 0.22 | needs q (diagnostic, not a filter) | FAIL |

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
| C9 | Deferred lift: run the `a` half of the split chain alone (it is the Euler test mod n), store its trajectory, run the `b` half only for candidates that pass | `bench2.c`, candidates near 9e9 at three sieve depths, results identical to the full test (0 mismatches) | CPU: 1.14x faster when 28 % of candidates are prime, 0.89x at 54 %, 0.68x when all are prime. The out-of-order CPU already runs both halves in parallel, so the split only pays when most candidates are composite. On a throughput-bound GPU a composite would cost about half the multiplications; not measured | No gain on CPU at sensible sieve depths; GPU unmeasured |

## Exact exclusions (proved, round 3)

`exact_exclusion.py`. p is Wieferich exactly when p^2 divides Phi_d(2), d = ord_p(2). So p is certainly not Wieferich whenever Phi_d(2) < p^2. This contains the known rule ord < 2 log2 p and is strictly stronger, because Phi_d(2) is about 2^phi(d) rather than 2^d.

| Rule | Primes below 10^9 excluded | Share |
|---|---|---|
| ord_p(2) < 2 log2 p (known) | 16 | 3.1e-7 |
| Phi_ord(2) < p^2 | 68 (7 of them in [10^8, 10^9)) | 1.3e-6 |

Neither excludes 1093 or 3511. The stronger rule is valid but removes at most one prime per order d, so it cannot matter for the search, and finding ord_p(2) costs more than the test.

## Candidate-list shrink at 64-bit scale (round 5)

`deep.c`, results in `deep_result.txt`. Window: the 2^30 odd integers in [2^62, 2^62 + 2^31). Test: 128-bit Montgomery, division-free start, verified against Python (finds 1093 and 3511, no hits among the first 3,000,000 primes of the window). One CPU thread; sieve is a plain bitmap sieve without bucketing.

| Sieve by primes up to | Candidates tested | Candidates per prime | Sieve time | Test time | Total | Speed vs 2^16 |
|---|---|---|---|---|---|---|
| 2^10 | 173,187,944 | 3.47 | 2.8 s | 97.6 s | 100.4 s | 0.67x |
| 2^13 | 133,681,498 | 2.68 | 4.6 s | 75.4 s | 80.0 s | 0.85x |
| 2^16 | 108,668,451 | 2.18 | 6.4 s | 61.3 s | 67.7 s | 1.00x |
| 2^20 | 87,161,808 | 1.74 | 8.7 s | 49.1 s | 57.8 s | 1.17x |
| 2^24 | 72,930,674 | 1.46 | 10.8 s | 41.1 s | 51.9 s | 1.30x |
| 2^28 | 59,667,572 | 1.19 | 12.6 s | 33.6 s | 46.2 s | 1.46x |
| 2^31 (complete) | 49,967,500 | 1.00 | 14.6 s | 28.2 s | 42.8 s | 1.58x |

- Test time is candidates times the measured 564 ns per test; sieve time is measured cumulatively.
- This removes composites only. No prime is skipped, so no expected find is lost and 1093 and 3511 are unaffected.
- On this CPU, deeper is better all the way to the complete sieve. One core-second of extra sieving removes 9.3 million candidates going from 2^16 to 2^20 and 4.9 million going from 2^28 to 2^31.
- On a GPU the balance depends on test throughput. Extra sieving on a CPU core pays only while the GPU tests fewer than those 5 to 9 million candidates per second per sieving core; beyond that the sieve itself has to run on the GPU or be bucketed. Not measured here (no GPU).

## Above 2^64 specifically (round 6)

`deep65.c`, results in `deep65_result.txt`. Window: the 2^30 odd integers in [2^64, 2^64 + 2^31). Here n needs 65 bits and n^2 up to 130 bits, so the test uses 3-limb (192-bit) Montgomery arithmetic mod n^2 with the division-free start (57 squarings instead of 64). Verified against Python on primes and composites above 2^64. One CPU thread.

| Sieve by primes up to | Candidates tested | Candidates per prime | Sieve time | Test time | Total | Speed vs 2^16 |
|---|---|---|---|---|---|---|
| 2^10 | 173,188,511 | 3.58 | 3.1 s | 153.4 s | 156.6 s | 0.66x |
| 2^13 | 133,681,478 | 2.76 | 5.1 s | 118.4 s | 123.5 s | 0.83x |
| 2^16 | 108,692,791 | 2.25 | 6.8 s | 96.3 s | 103.1 s | 1.00x |
| 2^20 | 86,997,171 | 1.80 | 9.0 s | 77.1 s | 86.1 s | 1.20x |
| 2^24 | 73,136,282 | 1.51 | 10.8 s | 64.8 s | 75.6 s | 1.36x |
| 2^28 | 60,578,731 | 1.25 | 12.7 s | 53.7 s | 66.3 s | 1.55x |
| 2^32 (complete in this window) | 48,409,740 | 1.00 | 17.9 s | 42.9 s | 60.8 s | 1.70x |

- A sieve to 2^32 is complete here: the smallest product of two primes above 2^32 exceeds 2^64 + 2^33. The survivor count matches 2^31/ln(2^64) = 48.4 million.
- The test costs 886 ns per candidate above 2^64 against 564 ns just below 2^62 (1.57x), because of the third limb. Composites are therefore more expensive to carry, and the complete sieve is worth more here (1.70x) than at 2^62 (1.58x).
- No prime is skipped. No hits among the first 2,000,000 primes above 2^64, as expected.

Scale of the job: [2^64, 2^65) holds about 4.1e17 primes and carries an expected 0.0155 Wieferich primes (1.5 % chance of one). At this CPU's rate the complete-sieve pipeline needs about 16,500 core-years for that interval. A GPU doing 10^9 tests per second would need about 13 years.

**Specialised arithmetic for [2^64, 2^65) (`bench65.c`).** Because n^2 < 2^130, the top limb of every residue and of the modulus is at most 3. A dedicated squaring that exploits this needs about 12 full multiplications per step instead of 21. It gives identical results on 300,000 odd n across the interval, but on this CPU it is not faster (897 ns against 871 ns, 0.97x): the CPU is limited by the carry chain, not by the number of multiplications. On a GPU, where 64-bit multiplications dominate, the lower count may pay; not measured.
