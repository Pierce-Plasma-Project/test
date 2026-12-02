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
