# How many Wieferich primes are there? What is proved, what is predicted

Short version: almost nothing about the *count* can be proved today. It is not even known whether there are infinitely many primes that are **not** Wieferich. What can be done is (1) prove a few narrow facts, (2) test the standard counting model very hard, and (3) read off what that model predicts for a search. The model passes every test on 455 million primes, and its prediction for a search above 2^64 is sobering.

## 1. The counting model and how well it fits

Model: for each prime p, the Fermat quotient q(p) behaves like a uniform random residue mod p, independently across primes. Then the number of primes in a range with |q(p)| <= A has mean sum min(1, (2A+1)/p), and the number of Wieferich primes (A = 0) in (a, b] has mean sum 1/p, which is ln(ln b / ln a) to high accuracy.

Test on every prime 11 <= p < 10^10 (`count_model.py`, 455,052,507 primes):

| \|q(p)\| <= A | Observed | Expected | z |
|---|---|---|---|
| A = 0 (Wieferich) | 2 | 2.22 | -0.15 |
| A = 1 | 9 | 6.67 | +0.92 |
| A = 10 | 48 | 44.80 | +0.53 |
| A = 100 | 336 | 333.27 | +0.17 |
| A = 1,000 | 2,508 | 2,511.44 | -0.08 |
| A = 10,000 | 19,211 | 19,122.47 | +0.72 |
| A = 100,000 | 144,910 | 144,880.88 | +0.09 |

- The model is right at every scale from "exact hit" up to 145,000 events. This is the direct evidence behind the ln ln x law; the 102 structure tests in `hypotheses.md` are the evidence that no subclass of primes departs from it.
- q(p)/p on the 404,204,977 primes in [10^9, 10^10), 1000 bins: chi-square 961.9 on 999 degrees of freedom (z = -0.83). Flat.
- Closest misses below 10^10 with |q| = 1: p = 29, 37, 3373, 1897121, 52368101, 126233057, 2001907169.
- The sum of 1/p over [10^9, 10^10) is 0.105360 against ln(ln b/ln a) = 0.105361, so the closed form is safe to extrapolate.

## 2. What the model predicts

Because the mean is ln(ln b / ln a), the chance of finding **nothing** in (a, b] is simply ln a / ln b.

| Range | Expected Wieferich primes | Chance of at least one |
|---|---|---|
| 11 to 10^10 (computed here) | 2.26 | 90 % (2 found) |
| 11 to 2^64 | 2.92 | 95 % (2 known) |
| 2^64 to 2^65 | 0.0155 | 1.5 % |
| 2^64 to 2^70 | 0.090 | 8.6 % |
| 2^64 to 2^80 | 0.22 | 20 % |
| 2^64 to 2^128 | 0.69 | 50 % |
| 2^64 to 2^640 | 2.30 | 90 % |

- Predicted total count up to x: about ln ln x. So infinitely many Wieferich primes are expected, but they thin out doubly-logarithmically.
- Non-Wieferich primes: all but about ln ln x of the primes up to x.
- Having only two below 2^64 where 2.9 are expected is unremarkable (probability of two or fewer is about 44 %).
- Consequence for a search: each doubling of the bit length of the search limit gives a 50 % chance of one new prime. Starting from 2^64, a search to 2^65 has about a 1.5 % chance of success. No filter changes this, because the expected finds are spread evenly over all primes in proportion to 1/p.

The published search limits (6.7*10^15 by Dorais and Klyve, later extended towards 2^64 by PrimeGrid) are quoted from memory and were not re-verified here; only the range below 10^10 was computed in this work.

## 3. What is actually proved

Let d = ord_p(2) and Phi_d the d-th cyclotomic polynomial.

**P1 (characterisation).** p is Wieferich exactly when p^2 divides 2^d - 1, and (for p not dividing d, which always holds since d divides p-1) exactly when p^2 divides Phi_d(2).
*Proof.* 2^(p-1) = (2^d)^((p-1)/d). Write 2^d = 1 + kp. Then 2^(p-1) = 1 + kp(p-1)/d mod p^2, so q(p) = -k/d mod p, which vanishes iff p | k. The primitive part of 2^d - 1 at p is Phi_d(2).

**P2 (exclusion).** If Phi_d(2) < p^2 then p is not Wieferich. This contains the classical rule d < 2 log2 p. It removes 68 primes below 10^9 (`exact_exclusion.py`), at most one per order d.

**P3 (few Wieferich primes of small order).** For a fixed d, the Wieferich primes of order d are distinct primes p > d whose squares all divide Phi_d(2) < 2^d. So there are fewer than d / (2 log2 d) of them, and the number of Wieferich primes with ord_p(2) <= y is O(y^2 / log y), whatever their size.

**P4 (computed here, unconditional).** No Wieferich prime of any size, other than 1093 and 3511, has ord_p(2) <= 100. (Later sharpened with complete factorisations of Phi_n(2): the bound is 226, see `rounds.md` round 8.) Also certified for 229 orders up to 504 (`small_order.py`).
*Method.* All primes below 10^10 were tested, so a new one exceeds 10^10 and its square divides the part of Phi_d(2) left after removing all prime factors below 10^9. Where that cofactor is below 10^20, or below 10^29 and not a square, this is impossible. The known ones have orders 364 and 1755. (Tables of complete factorisations of 2^n - 1 push this much further; that was not redone here.)

**P5 (trivially, from the computation).** Exactly two Wieferich primes lie below 10^10; the other 455,052,508 odd primes below 10^10 are proved non-Wieferich.

## 4. What is known only conditionally

- **Infinitely many non-Wieferich primes: only under the abc conjecture** (Silverman, 1988), with at least c log x of them up to x. The mechanism is P1: any prime dividing 2^n - 1 exactly once is non-Wieferich, and abc forces the squarefree part of 2^n - 1 to be large. Graves and Murty (2013) extended this to primes in arithmetic progressions p = 1 mod k.
- **Infinitely many Wieferich primes: no proof under any standard conjecture**, only the random model above.

## 5. What is open, and why proofs stall

- Is the set of Wieferich primes infinite? Finite? Open both ways.
- Is the set of non-Wieferich primes infinite? Open without abc. An unconditional proof would follow if, for infinitely many n, the largest prime factor of Phi_n(2) exceeded its square root (then P2 applies). The best proved lower bounds on that prime factor are only slightly larger than n, nowhere near 2^(phi(n)/2).
- Are all Mersenne numbers 2^q - 1 (q prime) squarefree? By P1 a repeated factor would be a Wieferich prime. Open.

## 6. Bottom line

- Provable today: narrow facts P1 to P5. None of them bounds the count in a useful way.
- Supported by all evidence: about ln ln x Wieferich primes up to x, uniformly spread over primes with weight 1/p. Tested here at seven scales on 455 million primes, with 102 attempts to find a subclass that deviates.
- For the search: the expected yield of a range depends only on the ratio of the logarithms of its end points.
