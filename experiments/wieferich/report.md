# Wieferich search: structural filters — negative result

**Result: no rule passes.** 103 distinct hypotheses (61 in a first round, 40 in a second, an all-features machine-learning model in a third, and a scan for closed-form quotients in a fourth) were tested on all 50,847,530 primes below 10^9 and none shows a near-miss deficit anywhere near the required significance. The Fermat quotient q(p) = (2^(p-1) - 1)/p mod p behaves as a uniform random residue with respect to every structure tried. There is no filter to recommend, and the success criteria were not weakened to produce one.

## What was done

| Step | Detail |
|---|---|
| Data | `gen.c` computes q(p) with split x = a + b*p arithmetic. Exploration: 11 <= p < 10^9 (50,847,530 primes, bases 2, 3, 5, 7). Held-out: 10^9 <= p < 10^10 (404,204,977 primes, base 2). Both prime counts match pi(x); quotients were checked against Python `pow`; the only zeros are 1093 and 3511. |
| Statistic | Near miss = \|q(p)\|/p < 0.01, q in (-p/2, p/2). Exact null probability per prime, (2*ceil(p/100) - 1)/p. |
| Test | Each hypothesis splits the primes into cells; z = (observed - expected)/sd per cell. A filter needs a strongly negative z. |
| Correction | 4,169 cells over all hypotheses. Corrected z > 5 requires raw \|z\| > 6.42. |

## Evidence

- **Exploration (p < 10^9):** most negative cell z = -4.35 (H73, see below), most positive z = +3.50, against a threshold of 6.42. Zero cells pass. Full table in `hypotheses.md`, raw numbers in `results.jsonl`.
- **Sensitivity:** the test would have detected a relative near-miss deficit of 0.9 % in a cell holding half of the primes, 2.0 % in a cell holding a tenth, 6.3 % in a cell holding one percent.
- **Held-out (10^9 to 10^10):** read twice, once after each round (`confirm_heldout.py`, `confirm2.c`), each time with the cell list fixed beforehand and nothing tuned afterwards. Since nothing qualified, these passes only check calibration and show that the most extreme exploration cells do not replicate:

| Cell | z on exploration | z on held-out | Held-out primes in cell |
|---|---|---|---|
| All primes (calibration; 1,017,230 near misses vs 1,016,951 expected on exploration) | +0.28 | -1.93 | 404,204,977 |
| H22 gap to next prime = 36 | +3.24 | -0.74 | 10,421,821 |
| H12 popcount(p^-1 mod 2^32) = 19 | +3.22 | -1.51 | 38,820,750 |
| H18 p = n^2 - 14 | +3.07 | -0.30 | 3,475 |
| H04 base-11 digit sum = 21 | -2.66 | -0.12 | 703,380 |
| H19 Zeckendorf weight = 18 | -2.28 | +0.82 | 4,919,874 |
| H03 base-5 digit sum = 35 | -2.26 | -0.76 | 30,380,186 |
| H73 p = 7 mod 8, 2^((p+1)/4) mod p in [0.06p, 0.08p) (round 2) | -4.35 | -0.65 | 2,021,372 |
| H91 2^(2^8) mod p in the top 2 % of [0, p) (round 2) | -3.07 | -0.22 | 8,077,307 |
| H64 base-12 digit sum = 75 (round 2) | +3.15 | +0.69 | 1,058,774 |

The H73 cell was the strongest signal of the whole study (raw z = -4.35; about a 1-in-20 event somewhere among 4,164 cells). On 2 million fresh primes it is gone.

## Hypothesis families covered (all beyond the previously ruled-out list)

First round (H01-H61):

- **Digits and shape of p:** digit sums in bases 3, 5, 7, 10, 11, factorial base and Zeckendorf; palindromes; position inside the binade; bits 20-29; runs of 0s and 1s; bit transitions; NAF weight; popcount of 3p and p^2; 2-adic inverse of p; sqrt and cube-root fractional parts; p = n^2 +- k; Collatz stopping time.
- **Residues:** prime moduli 521-1097; joint classes mod 30030, 2^16, 3^8, 5^5, 7^4; combinations over all primes up to 97.
- **Neighbouring primes:** gaps on both sides, isolation, balanced primes, prime index, serial dependence on the previous prime's quotient.
- **p - 1 and p + 1:** number of prime factors, every smoothness level, odd square factors, (p+1)/2 prime, 2p-1 prime.
- **Order and index of 2:** exact index, l-th power residuacity for l = 8 to 32, orbit length, 2-adic valuation, popcount and residues of the order, least primitive root, index of 3, index of 1+sqrt2, near-divisors of 2^e - c.
- **Quadratic forms and class numbers:** a^2+b^2 (residues, argument, small components), x^2+2y^2, x^2+3y^2, h(-p) for p < 4*10^6.
- **Other quotients:** bases 3, 5, 7 (non-linear), Wall-Sun-Sun quotient, joint near misses, second p-adic digit, truncated harmonic sums, continued fraction and low digits of q(p)/p.

Second round (H62-H101):

- **More digit and shape tests:** alternating bit sum, adjacent-11 counts and Rudin-Shapiro sign, base-6 and base-12 digit sums, distinct digits, reversal primes, p mod floor(sqrt p), moduli 2^k +- 1, position in the decade, Stern diatomic value, continued fraction of p/2^L, polynomials n^2+n+A, Jacobi symbols against composite Mersenne numbers.
- **Cheap partial chains (would-be pre-tests):** 2^(2^k) mod p, partial Lucas-Lehmer chain, Montgomery constants, square roots of 2 and -1 and cube roots of unity mod p.
- **Non-abelian splitting:** number of roots of x^3-x-1, x^4-x-1, x^5-x-1 mod p; Frobenius trace of the elliptic curve 11a.
- **Other orders and quotients:** indices of 5, 7, 10; Fibonacci entry point; omega of ord_p(2) and prime order; Pell quotient; quotient to the base of the least primitive root; Wilson quotient; B_{p-3} and E_{p-3} proxies; sign of ((p-1)/2)!.
- **More forms and factor structure:** cubic Jacobi sum 4p = L^2+27M^2, joint a^2+b^2 and x^2+2y^2 data, divisor counts of p+-1, second largest prime factor of p-1, period of the continued fraction of sqrt(p).
- **More neighbourhood tests:** p +- 2^k prime, k*p+1 prime, second differences, gap-pair constellations, local prime density.

Third round:

- **H102, all features at once.** A gradient-boosted model (LightGBM, 300 trees, 94 features: bits, residues, gaps, orders and indices, factor structure, quadratic forms, splitting types) was trained on p < 7*10^8 to predict near misses and scored on 3,000,000 unseen primes in [7*10^8, 10^9). Validation AUC = 0.50043 +- 0.00119 (z = +0.36). The primes it scored as least likely to be near misses had 637 near misses against 600 expected in the lowest 1 % and 6,066 against 6,000 in the lowest 10 %: no deficit. On its own training data the model reaches AUC 0.62, which is pure memorised noise. So no combination of these features predicts anything either.
- **Proved exclusions, taken to their limit.** p is Wieferich exactly when p^2 divides Phi_d(2) with d = ord_p(2), so every prime with Phi_d(2) < p^2 is excluded. This is strictly stronger than the known ord < 2 log2 p rule, and it removes 68 primes below 10^9 instead of 16 (`exact_exclusion.py`). That is 1.3 in a million, and at most one prime per order d, so it cannot shrink the search.

## What "lowering the search space" can and cannot mean here

- **Skipping primes:** not supported by anything found. The proved exclusions are negligible, and the statistical tests rule out near-miss deficits above about 1-2 % in any class holding a tenth of the primes or more.
- **Skipping composites:** this is the only part of a candidate list that can be removed without loss. If the sieve stops well short of sqrt(N), a large share of tested candidates are composite (46 % at a sieve bound of 1000 near 10^10). Sieving deeper, or a cheaper compositeness stage, removes exactly those.
- **Cheaper tests:** C1, C4 and C9 in `hypotheses.md`.

## How many Wieferich primes to expect

See `counting.md`. In brief: the random model (q(p) uniform mod p) matches the data at every scale, from exact hits (2 observed, 2.22 expected below 10^10) to 144,910 primes with |q| <= 100,000 (144,881 expected). It predicts about ln ln x Wieferich primes up to x, so the chance of at least one in (a, b] is 1 - ln a/ln b: 1.5 % for 2^64 to 2^65, 50 % for 2^64 to 2^128. Proved facts are narrow: the cyclotomic characterisation and exclusion, a bound on Wieferich primes of small order, and a certificate computed here that no Wieferich prime of any size other than 1093 and 3511 has ord_p(2) <= 100. Infinitely many non-Wieferich primes is known only under the abc conjecture.

## Range already covered: skip everything below 2^64

PrimeGrid completed the base-2 search up to 2^64 on 29 December 2022 (checksummed, each subinterval double-checked) and found only 1093 and 3511 (OEIS A001220, MathWorld, Wikipedia; see `literature.md`). If the planned search lies below 2^64, all of it is already done and no expected find remains there. This rests on a third party's computation: only the range below 10^10 was verified in this work. It is not a structural rule, and above 2^64 it removes nothing.

## The one shrink that is real: composites in the candidate list (measured at 2^62)

`deep.c`. In the window [2^62, 2^62 + 2^31), a sieve by primes up to 2^16 leaves 108.7 million candidates of which only 50.0 million are prime: 2.18 candidates tested per prime. Sieving to 2^31 leaves the primes alone. On one CPU core the whole pipeline (sieve plus test) runs 1.58x faster than with a 2^16 sieve and 2.35x faster than with a 2^10 sieve; the extra sieving costs 8 s against 33 s of tests saved. Full table in `hypotheses.md`. This is lossless, but it removes composites, not primes, and on a fast GPU the sieve becomes the bottleneck before the complete depth is reached. It is a cost reduction in the sense of the original brief, not a pruning rule.

## Above 2^64 (the only range left)

`deep65.c`, table in `hypotheses.md`. Measured on the 2^30 odd integers starting at 2^64 with a 192-bit test verified against Python:

- **Prime-pruning:** none. Nothing found in this work or the literature removes primes above 2^64.
- **Composites:** a sieve to 2^16 sends 2.25 candidates to the test per prime; a sieve to 2^32 is complete in this window and sends 1.00. End to end on one CPU core that is 1.70x faster (103.1 s to 60.8 s per window).
- **Test cost:** 886 ns per candidate against 564 ns just below 2^62, because n^2 no longer fits 128 bits. The division-free start saves 7 of 64 squarings.
- **Yield:** [2^64, 2^65) holds about 4.1e17 primes for an expected 0.0155 finds. That is roughly 16,500 CPU core-years at the measured rate, or about 13 years for a GPU testing 10^9 candidates per second.

## Success criteria, one by one

| Criterion | Status |
|---|---|
| 1. Rule cheaper than one exponentiation | No rule exists to cost. |
| 2. Proof, or deficit at z > 5 after Bonferroni | **Not met.** Best raw z = -4.35; needed -6.42. No new exact exclusion was found either. |
| 3. Held-out replication | Nothing to replicate. The strongest exploration cells vanish on held-out data. |
| 4. End-to-end speedup | Not applicable to pruning. Cost reductions below were timed on CPU only. |
| 5. 1093 and 3511 retained | Trivially: nothing is excluded. |

## Two caveats worth knowing

- **A deficit would not have been enough anyway.** Skipping a class that holds a fraction f of primes and has near-miss rate ratio r saves f of the work and gives up f*r of the expected finds. Only r close to 0, or a proof, lets an exhaustive search skip without loss. The data rule out even small deficits, so this did not arise.
- **Some features are not filters.** H50-H55, H58, H87 and H88 need a second exponentiation or q itself; they test whether the random model breaks, not whether work can be saved.
- **Some tests have low power.** H49 (class numbers) covers 141,642 primes; H72, H77-H79 and H100 cover only the 78,494 primes below 10^6; H61, H56 and H85 cover p < 10^8.
- **One artifact was caught and corrected.** H88 first showed an enormous z because the least primitive root is 2 for about a third of primes, where the quantity is q_2 itself. It was rerun on primes with g != 2 and is null.

## Cost reductions (separate from pruning)

Timed on one CPU core of the analysis container, p near 10^10. **No GPU was available, so nothing here is measured on the RTX 5090**; treat these as leads to benchmark in the real kernel.

| Idea | Finding |
|---|---|
| C1 Start from 2^(top exponent bits) | Exact; 4-8 % faster in two runs here (5-6 of 33 squarings skipped). About 6-7 of 63 squarings for 64-bit p. |
| C4 Division-free base-2 Montgomery start | Verified correct on 17,976 primes (`verify_noR.py`); removes the per-prime R mod p^2 division. Speed unmeasured. |
| C3 Sieve depth | Sieve by q while c_test * e^-gamma / ln q > c_mark. On CPU (1.67 ns per candidate to sieve vs 427 ns per test) that means sieving to sqrt(N). |
| C2 Euler prefilter mod p | Rejected: stage 1 costs 0.62 of the full test, so it loses unless under 38 % of survivors are prime. |
| C9 Deferred lift (Euler half first, quotient half only for survivors) | Exact, results identical. On CPU it only wins when most candidates are composite: 1.14x at 28 % primes, 0.89x at 54 %, 0.68x at 100 %. A GPU counts multiplications rather than latency, so the balance may differ there; unmeasured. |
| C5-C8 Batching, batched inversion, harmonic identities, smaller exponents | Rejected by analysis; see `hypotheses.md`. |

## Reproduce

```
gcc -O3 -march=native -fopenmp -o gen gen.c -lm
gcc -O3 -march=native -fopenmp -o feat feat.c -lm
gcc -O3 -march=native -fopenmp -o feat2 feat2.c -lm
gcc -O3 -march=native -fopenmp -o classno classno.c
gcc -O3 -march=native -fopenmp -o feat3 feat3.c -lm
gcc -O3 -march=native -fopenmp -o small small.c
gcc -O3 -march=native -fopenmp -o cfper cfper.c -lm
mkdir -p data
./gen 11 1000000000 data/ex 64 4            && cat data/ex.0* > data/explore.u32 && rm data/ex.0*
./gen 1000000000 10000000000 data/ho 256 1  && cat data/ho.0* > data/heldout.u64 && rm data/ho.0*
./feat && ./feat2 && ./classno 4000000 > data/classno.txt
./feat3 && ./small 1000000 > data/small.txt && ./cfper 100000000    # feat3 needs data/feat.u32
rm -f results.jsonl
python3 h_batch1.py     # H00-H21
python3 h_batch1b.py    # H22-H27 (split off: one process exceeded 15 GB RAM)
python3 h_batch2.py     # H28-H49
python3 h_batch3.py     # H50-H61
python3 h_batch4.py     # H62-H101 (p-only part)
python3 h_batch5.py     # H62-H101 (feature-based part; resumable)
python3 h_ml.py         # H102 (needs: pip install lightgbm)
python3 exact_exclusion.py
python3 h_rational.py   # H103, reads both ranges with a cell fixed in advance
python3 count_model.py  # counting model test, writes count_model.json
python3 small_order.py  # certificate for small orders
python3 confirm_heldout.py                  # held-out pass after round 1
gcc -O3 -march=native -fopenmp -o confirm2 confirm2.c -lm && ./confirm2   # held-out pass after round 2
python3 make_md.py                          # writes hypotheses.md
gcc -O3 -march=native -o bench bench.c -lm && ./bench
gcc -O3 -march=native -o sievebench sievebench.c -lm && ./sievebench
python3 verify_noR.py
gcc -O3 -march=native -o bench2 bench2.c -lm && ./bench2
gcc -O3 -march=native -o deep65 deep65.c && ./deep65   # same experiment just above 2^64 (192-bit test, ~1.3 GB RAM)
gcc -O3 -march=native -o deep deep.c && ./deep   # sieve-depth experiment at 2^62 (needs ~1 GB RAM, ~3 min)
```

Data files (about 14 GB) are not committed; generation takes roughly 5 minutes on 4 cores, the feature files about 45 minutes, the analysis about 40 minutes. Needs gcc, Python 3 and NumPy 2.
