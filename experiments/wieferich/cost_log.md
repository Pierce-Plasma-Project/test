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
