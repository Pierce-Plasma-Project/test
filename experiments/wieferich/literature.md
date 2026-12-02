# Literature check: is there a published way to shrink the Wieferich search space?

Date of search: 2 December 2026. Method: web search only. Full-text fetches of Wikipedia, arXiv and the paper hosts were blocked by this session's network settings, so statements below come from search summaries and from the classical literature as I know it; items I could not read in full are marked.

## Result

No. Nothing found gives a proved or statistical rule that removes a meaningful share of primes from a base-2 Wieferich search, and the newly reported proof of the Riemann hypothesis does not change that.

## What was found

| Source | What it gives | Use for pruning |
|---|---|---|
| Crandall, Dilcher, Pomerance, Math. Comp. 66 (1997) | Search to 4*10^12; heuristic probability 1/p per prime; the remark that primes whose binary ones lie in arithmetic progression cannot be Wieferich | The excluded class is p = (2^(mk)-1)/(2^k-1). It is a special case of the cyclotomic rule Phi_d(2) < p^2 already counted here (68 primes below 10^9) |
| Dorais, Klyve, J. Integer Seq. 14 (2011) | Search to 6.7*10^15 with double-precision Montgomery arithmetic and a "memoryless" sieve that removes composites quickly | Speed and composite removal only; every prime is tested |
| Silverman (1988); Graves and Murty (2013); number-field versions (arXiv 1610.00488, 2503.19144, 2002.11941) | abc implies infinitely many non-Wieferich primes | About existence, not about which primes to skip |
| Murty and Seguin | Finitely many super-Wieferich primes implies infinitely many non-Wieferich primes | Same |
| arXiv 2609.00039 (math.GM, unrefereed, not read in full) | Links the abc defect of (1, 2^m - 1, 2^m) to Wieferich primes dividing 2^m - 1 | No condition on individual primes |
| arXiv 2605.13460, 2609.13904, 2601.12753, 2508.08472 (2026) | Wieferich conditions in monogenicity criteria and in number fields; all state that only 1093 and 3511 are known | None |
| Alexandru, Cobeli, Vajaitu, Zaharescu, "Statistical distribution of Fermat quotients" | Under GRH, the quotients q_p(l) over primes l << p log^2 p cover all residues mod p | Fixed p, varying base: the wrong direction for this search (see below) |

## The Riemann hypothesis

Reported status (from search results, not independently checked by me): Levent Alpoge released a Lean proof on 20 November 2026; the Lean FRO and the Mathlib Initiative certified it on 21 November; it covers the Riemann hypothesis for all Dirichlet L-functions; a much shorter Lean proof of the same theorems followed on 25 November. A separate 940-page manuscript by Masullo claiming the Hecke L-function case is not formally verified.

Why it does not help here:

- **What GRH for Dirichlet L-functions controls.** The map a -> q_p(a) is a Dirichlet character mod p^2 of order p. GRH gives strong statements for a *fixed prime p* as the *base a varies*: some prime base below about 4 log^2 p has q_p(a) != 0 (Lenstra's bound, now unconditional if the proof stands), and q_p(l) equidistributes over primes l.
- **What the search needs.** The opposite direction: a *fixed base 2* and a *varying prime p*. Each p brings a different character, and GRH says nothing about how the value at 2 behaves from one modulus to the next.
- **Why Artin-type arguments do not transfer.** Results such as Hooley's proof of Artin's primitive root conjecture work because "2 has index divisible by k mod p" is a splitting condition of p in a fixed field Q(zeta_k, 2^(1/k)), so Chebotarev with a GRH error term applies. "2^(p-1) = 1 mod p^2" is not a splitting condition in any fixed number field, so there is no L-function whose zeros govern it. Those arguments would also need GRH for Kummer fields (Hecke L-functions), which the verified proof is not reported to cover.
- **What becomes rigorous.** Explicit prime-counting error terms, so the sums of 1/p in `counting.md` can be bounded exactly, and deterministic Miller-type primality tests. Neither removes candidates.

## Follow-up (later the same day)

- Search limit confirmed from several sources (OEIS A001220, MathWorld, Prime-Wiki): PrimeGrid completed the base-2 search to 2^64 on 29 December 2022, with checksummed double-checking, and has no plans to continue. Only 1093 and 3511 are known as of October 2026.
- A search for proved "cannot be Wieferich" classes returned only Johnson's result that Mersenne primes are not Wieferich (a case of the small-order rule) and the converse remark that a prime whose square divides a Fermat or Mersenne number must be Wieferich.
- A search for an amortised algorithm computing Fermat quotients for all primes in an interval (remainder-tree style, as exists for Wilson quotients) found nothing. For Wieferich the direct test is already O(log p) multiplications per prime, so such a method would not be expected to win.
- Full texts are still unread: a new environment allowing arxiv.org, Wikipedia and the two paper hosts was approved, but the fetch tool does not use the session proxy and a direct download was refused by the permission system.
- New experiment H103 (`h_rational.py`): if any family of primes had a closed-form quotient (the source of every proved exclusion), q(p) would equal a small rational a/m mod p more often than chance. On 454,974,013 primes from 10^6 to 10^10: 2,048 such primes against 2,078 for uniform surrogates (z = -0.47). The scan does pick up the known case 2^31 - 1 with q = -1/31, and nothing in excess.

## Consequence

The position in `report.md` stands. The only lossless reduction of a candidate list is removing composites (deeper sieving). For the primes themselves, the proved exclusions cover about one prime in a million, and 102 statistical tests plus an all-features model found nothing.

## Sources

- https://leanprover-community.github.io/blog/posts/riemann-hypothesis/
- https://www.math.uwaterloo.ca/~mrubinst/alpoge_claude_grh/
- https://arxiv.org/abs/2612.00887
- https://www.scientificamerican.com/article/anthropic-mathematician-claims-to-prove-riemann-hypothesis-most-famous-problem-in-all-of-math/
- https://www.aljazeera.com/news/2026/11/21/riemann-hypothesis-has-the-worlds-most-famous-maths-problem-been-cracked
- https://en.wikipedia.org/wiki/Alp%C3%B6ge's_proof_of_the_Riemann_hypothesis
- https://math.dartmouth.edu/~carlp/PDF/paper111.pdf
- https://cs.uwaterloo.ca/journals/JIS/VOL14/Klyve/klyve3.pdf
- https://en.wikipedia.org/wiki/Wieferich_prime
- https://mast.queensu.ca/~murty/murty-seguin-jnt.pdf
- https://arxiv.org/abs/2609.00039
- https://arxiv.org/pdf/2605.13460
- https://arxiv.org/pdf/2609.13904
- https://arxiv.org/pdf/2601.12753
- https://arxiv.org/pdf/2508.08472
- https://arxiv.org/pdf/1610.00488
- https://arxiv.org/pdf/2503.19144
- https://www.sciencedirect.com/science/article/abs/pii/S0960077922005458
