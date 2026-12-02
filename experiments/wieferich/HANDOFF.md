# Handoff: Wieferich / Wall-Sun-Sun project

Written for a reader with no access to the conversation. Repo: `pierce-plasma-project/test`, branch `claude/wieferich-prime-filter-9luqwu`, directory `experiments/wieferich/`.

## 1. What the owner wants

1. Originally: a rule that lets an exhaustive GPU search (RTX 5090) for Wieferich primes, 2^(p-1) = 1 mod p^2, skip primes without losing expected finds. Baseline: sieve small factors, test 2^((p-1)/2) = +-1 mod p^2 with split x = a + b*p Montgomery arithmetic.
2. Later: mathematical progress on how many Wieferich / non-Wieferich primes exist, and the same for Wall-Sun-Sun (WSS) primes, p^2 | F_(p-(5/p)).
3. The owner repeatedly asked to "keep going until a breakthrough". They prefer mathematical results over engineering. They offered the 5090 for data.

## 2. Bottom line

- **No rule removes a meaningful share of primes from a search.** This is the settled conclusion, not a gap in effort.
- **The range below 2^64 is already done**: PrimeGrid finished both the Wieferich and WSS searches to 2^64 in December 2022 with double-checking (taken from OEIS/MathWorld/Wikipedia; only p < 10^10 was verified here). Only 1093 and 3511 are Wieferich; no WSS prime is known.
- **The mathematical frontier is one specific open problem**: show that 2^n - 1 (or F_n) fails to be a powerful number for infinitely many n. Everything proved here stops one step short of it. It currently follows only from the abc conjecture.
- **No GPU was available.** All timings are single-core CPU.

## 3. Notation

q(p) = (2^(p-1) - 1)/p mod p. d = ord_p(2). Phi_n = n-th cyclotomic polynomial. v(p) = exact power of p dividing 2^(p-1) - 1 (non-Wieferich: v = 1; "super-Wieferich": v >= 3). z(p) = rank of apparition in Fibonacci; w(p) = exact power of p dividing F_z(p); Phi^F_n = primitive part of F_n.

## 4. Data and how it was made

| File (in `data/`, not committed, ~14 GB, regenerable) | Content |
|---|---|
| `explore.u32` | p, q_2, q_3, q_5, q_7 for all 50,847,530 primes 11 <= p < 10^9 |
| `heldout.u64` | p, q_2 for all 404,204,977 primes 10^9 <= p < 10^10 |
| `feat.u32`, `feat2.u32`, `feat3.u32` | per-prime features for p < 10^9: index of 2, 3, 5, 7, 10; factor structure of p+-1; quadratic-form representations; least primitive root; Fibonacci quotient and entry index; Pell quotient; splitting types; etc. Column layouts are in the headers of `feat.c`, `feat2.c`, `feat3.c` |
| `classno.txt`, `small.txt`, `cfper.u32` | class numbers h(-p), Wilson quotients and related O(p) invariants, continued-fraction periods (small ranges) |

`gen.c` is the generator (verified against Python `pow`). Reproduction commands are at the end of `report.md`.

## 5. Statistical search for a filter (finished, negative)

- Statistic: near miss = |q(p)|/p < 0.01. Null: q uniform mod p. Each hypothesis splits primes into cells; z per cell.
- 103 hypotheses, 4,169 cells; Bonferroni threshold for corrected z > 5 is raw |z| > 6.42. Strongest cell: z = -4.35 (H73), which gave z = -0.65 on held-out data. Zero cells pass.
- A LightGBM model on 94 features (H102) has out-of-sample AUC 0.50043 +- 0.00119.
- Sensitivity: a 2 % relative deficit in a class holding 10 % of primes would have been detected.
- Counting model check: #{p < 10^10 : |q(p)| <= A} matches the 1/p model for A = 0 (2 vs 2.22) through A = 100,000 (144,910 vs 144,881). Same for the Fibonacci and Pell quotients below 10^9.
- Files: `hypotheses.md` (full table), `results.jsonl`, `report.md`, `counting.md`.
- One artifact was caught: quotient to the base of the least primitive root trivially equals q_2 when that root is 2 (H88, fixed).

## 6. Proved results (proofs in `math_notes.md`)

Base 2:

| Label | Statement |
|---|---|
| Thm 1 | 2^d = 1 + kp gives q(p) = -k/d mod p; p Wieferich iff p^2 divides Phi_d(2) |
| Thm 2 | Any integer polynomial g vanishing at the Teichmuller lift of 2 is a multiple of Phi_d, and q(p) = -g(2)/(2p g'(2)). So the closed form is unique; relations like p divides 2^a + 2^b + 1 give no exclusion |
| Thm 3 | Cofactor rule: if Phi_d(2) = F*G coprime and p divides F, then p Wieferich iff p^2 divides F; excluded if F < p^2 |
| Cor 4 | Aurifeuillian exclusion: for d = 4 mod 8, Phi_d(2) = L_d * M_d (from 2^(2m)+1 = (2^m - 2^((m+1)/2) + 1)(2^m + 2^((m+1)/2) + 1)). Proved exclusions below 10^9: 68 by Phi_d(2) < p^2, 31 more by this, 99 total |
| Prop 5, 6 | Infinitely many non-Wieferich primes iff Phi_n(2) has a primitive prime factor of multiplicity one for infinitely many n. Sufficient: largest prime factor of a coprime piece exceeds its square root; a density delta of such n gives delta*log2(x) non-Wieferich primes |
| Thm 10, 10a | Phi_n(2) = 3 mod 4 for squarefree n >= 3 and = 5 mod 8 for n = 4*(odd squarefree). Hence #{p <= x : v(p) odd} >= (7/pi^2 - o(1)) log2 x, unconditionally |
| Cor 10b | Same for every base a = 2 mod 4, and in progressions p = 1 mod k (squarefree k) with constant (6/pi^2) * prod 1/(l+1) |
| Cor 11 | (non-Wieferich count) + (super-Wieferich count) >= (6/pi^2 - o(1)) log2 x. So finitely many primes with p^3 dividing 2^(p-1) - 1 implies >= 0.877 ln x non-Wieferich primes, without abc |
| Prop 8 | Average over bases a <= x^2 of the number of base-a Wieferich primes up to x is log log x + O(1) |
| Prop 9 | Under GRH for Dirichlet L-functions: every p is non-Wieferich to some prime base below 8 log^2 p |
| Small orders | From complete factorisations computed here: no Wieferich prime of any size other than 1093 has ord_p(2) < 227 |

Fibonacci / Lucas sequences:

| Label | Statement |
|---|---|
| Thm 12 | For prime q: F_q = 5 mod 8 if q = 5, 7 mod 12 (non-square unless q = +-1 mod 24), L_q is a non-square mod 8 if q = 5, 7, 11 mod 12. So >= (3/2 - o(1)) pi(log_phi x) primes with w(p) odd. NOTE: Cohn's theorems (F_n square only for n = 0, 1, 2, 12; L_n square only for n = 1, 3) upgrade this to all primes q, giving (2 - o(1)) pi(log_phi x). This upgrade is not yet written into `math_notes.md` |
| Thm 13 | Same argument for any Lucas sequence with a non-square residue class of prime indices: Pell, Jacobsthal, (3^n-1)/2, (5^n-1)/4, others (`lucas_general.py`). None found for 3^n - 2^n |
| Thm 14, Cor 15 | WSS iff p^2 divides Phi^F_z; cofactor rule; Aurifeuillian split from L_5n = L_n (5F_n^2 - 5F_n + 1)(5F_n^2 + 5F_n + 1). Below 10^9: 96 + 23 = 119 primes proved non-WSS |
| Small ranks | No WSS prime of any size has rank below 383 (complete factorisations here; published tables reach n = 1000) |

Novelty caveat: full texts of papers could not be fetched (network/permission limits); only web-search summaries were read. The qualitative form of Cor 11 is a theorem of Murty and Seguin (via Siegel's theorem). Nothing matching Thm 2, Cor 4, the explicit rate in Thm 10, or Thm 12-15 turned up, but priority is not claimed.

## 7. In progress

- **Composite Fibonacci indices.** Rule mod 7 (period 16): for odd squarefree n, Phi^F_n is a non-residue mod 7 iff an odd number of divisors d of n have d mod 16 in {5, 7, 9, 11}. Verified for n <= 6000 (`fib_semiprime.py`); certifies a positive proportion of semiprime indices, none with three or more prime factors.
- **Rule mod 13 (period 28), derived and verified numerically** (`fib_mod13.py`: 42,278 indices below 3,000,000, 0 mismatches; a written proof is not yet in `math_notes.md`): for squarefree n whose primes are all = 9 or 25 mod 28, with a primes = 9 and b primes = 25, Phi^F_n is a non-residue mod 13 iff a != b mod 3. Would give #{p : w(p) odd} >> L/(log L)^(5/6), L = log x.
- Structural reason (derived, useful): the parity of certified divisors lives in the group algebra F_2[(Z/T)^*]; 2-group parts are nilpotent (so only indices with few prime factors), odd-order parts are not (so many prime factors are possible). Predicted best rate by this method: L/(log L)^eps, never positive density from one modulus.
- Empirically every odd squarefree n <= 6000 is certified by some prime modulus below 200, and no primitive part is a square.
- **The owner was told plainly that this line does not serve the main goal** (congruences can show "not a square", never "not powerful").

## 8. Tried and failed

- Uniform proof that Phi_n(2) is never a square for the remaining n (n divisible by 8, or by an odd square): individual Jacobi-symbol certificates exist for every n <= 1500, but no uniform choice; structured moduli 2^(n+-1) - 1 always give +1 (`r1_nonsquare.py`, `r11_symbols.py`).
- Any route from odd valuation to valuation one.
- Deferred-lift two-stage test and a specialised squaring for [2^64, 2^65): correct, no CPU gain.
- Large prime factor condition: holds for about 82 % of pieces for both Phi_n(2) (n <= 400) and Phi^F_n (n <= 600); heuristic limit ln 2. Conjecture 7 in the notes; no proof.

## 9. What RH / ERH do and do not give (status from search, unverified)

- RH and GRH for Dirichlet L-functions: Lean proof by Alpoge, certified 21 November 2026.
- ERH for Dedekind zeta functions of totally real and CM fields (Axiom, 29 November 2026): Lean, conditional on three published theorems imported as axioms.
- GRH for Hecke L-functions (Masullo manuscript): unverified, with reported errors.
- Consequence here: nothing. GRH controls q_p(a) for fixed p and varying a; the problem fixes a = 2 and varies p. The Wieferich condition is not a Frobenius condition in a fixed field. Hooley-type results need Kummer fields, not covered. Even full ERH gives only the Murata-Pomerance bound n^(4/3) for the largest prime factor of 2^n - 1, exponentially short.

## 10. Heuristics and evidence

- Random model: P(q_p(a) = 0) = 1/p, about ln ln x Wieferich primes; P(none in (a, b]) = ln a / ln b. So 2^64 to 2^65 has a 1.5 % chance of a find; 2^64 to 2^128 has 50 %.
- Competing view: Gras's binomial heuristic and Voloch's function-field analogy suggest finitely many per base.
- Data favour 1/p out to the largest p available: bases 2, 3, 5, 7 with 1000 <= p < 10^9 give 7 zeros vs 4.38 expected; 25 prime bases with p < 10^6 give 19 vs 27.1. Super-Wieferich pairs for bases 2..100, p < 10^6: 24 vs 27.4 expected, largest p = 113.
- No WSS prime below 2^64 against about 3.0 expected: probability 4.9 %.

## 11. Engineering results (CPU only)

| Item | Result |
|---|---|
| Complete sieve near 2^64 (`deep65.c`) | 2.25 candidates per prime at sieve bound 2^16, 1.00 at 2^32; 1.70x end to end. Test costs 886 ns above 2^64 vs 564 ns just below 2^62 |
| Same near 2^62 (`deep.c`) | 2.18 candidates per prime; 1.58x |
| Division-free base-2 Montgomery start (`verify_noR.py`) | Correct; saves 7 of 64 squarings and the per-prime R mod p^2 division |
| Scale | [2^64, 2^65) holds about 4.1*10^17 primes; about 13 years for a GPU at 10^9 tests per second |

## 12. Suggested next steps, in order of value

1. If the owner wants a find: check current search limits for other bases (not verified here) and consider those; base 2 above 2^64 has very poor odds.
2. Time the sieve depth and test variants on the actual 5090 kernel; the CPU sieve becomes the bottleneck once the GPU exceeds roughly 5-9 million tests per second per sieving core.
3. Mathematics worth attempting: a uniform proof that Phi_n(2) is not a square for all n (raises the constant in Thm 10 to 1); writing up section 6 as a note after reading the Murty-Seguin, Gras and arXiv 2611.20650 papers in full to settle novelty.
4. Not worth more time: further statistical hypotheses of the same kind; further congruence certificates for composite Fibonacci indices.

## 13. File map

| File | Purpose |
|---|---|
| `report.md` | Main report on the filter search, with reproduction commands |
| `hypotheses.md` | All 103 hypotheses plus the cost-reduction log |
| `counting.md` | Counting model test, predictions, what is proved vs conditional |
| `math_notes.md` | All theorems and proofs |
| `rounds.md` | Log of the twenty later rounds, including failures |
| `literature.md` | Literature check and RH discussion |
| `wf.py`, `h_batch*.py`, `h_ml.py`, `h_rational.py`, `confirm_heldout.py`, `confirm2.c` | Statistical harness and tests |
| `exact_exclusion.py`, `aurif.py`, `small_order.py`, `phi_factor.py`, `odd_valuation.py` | Base-2 exclusions, factorisations, mod 4 lemma |
| `wss.py`, `lucas_general.py`, `fib_semiprime.py` | Wall-Sun-Sun and Lucas-sequence work |
| `gen.c`, `feat*.c`, `bench*.c`, `deep*.c`, `sievebench.c` | Generators and benchmarks |
