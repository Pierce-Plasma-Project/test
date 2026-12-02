# Mathematical notes on the three directions

Notation: p an odd prime, q(p) = (2^(p-1) - 1)/p mod p, d = ord_p(2), Phi_n the n-th cyclotomic polynomial. "Wieferich" means q(p) = 0. Everything marked **Theorem** or **Proposition** is proved below; everything marked **Data** was computed here; nothing here removes a meaningful share of primes from a search, and section 4 explains why.

## 1. Closed forms for q(p)

**Lemma 1 (logarithm property).** For integers a, b prime to p: q_p(ab) = q_p(a) + q_p(b) mod p, and if A = 1 + kp then q_p(A) = -k mod p.
*Proof.* (ab)^(p-1) - 1 = (a^(p-1) - 1) b^(p-1) + (b^(p-1) - 1), divide by p. And (1 + kp)^(p-1) = 1 - kp mod p^2.

**Theorem 1 (characterisation).** Write 2^d = 1 + kp. Then q(p) = -k/d mod p. Hence p is Wieferich iff p^2 | 2^d - 1 iff p^2 | Phi_d(2).
*Proof.* Lemma 1 with A = 2^d gives d q(p) = -k. Since d | p - 1, p does not divide d, so p^2 | 2^d - 1 iff p^2 | Phi_d(2) (the other cyclotomic factors Phi_e(2), e | d, e < d, are prime to p because d is the exact order).

**Theorem 2 (the closed form is unique).** Let w in Z_p be the Teichmuller lift of 2 (the root of unity congruent to 2 mod p). For any g in Z[x] with g(w) = 0 and p not dividing g'(2),

  q(p) = -g(2) / (2 p g'(2)) mod p.

Every such g is a multiple of Phi_d. Consequently any exclusion "0 < |g(2)| < p^2, so q(p) != 0" obtained from an integer polynomial relation satisfied by 2 mod p is implied by the single case g = Phi_d.
*Proof.* w = 2^p = 2 + 2p q(p) mod p^2. Taylor: 0 = g(w) = g(2) + 2p q(p) g'(2) mod p^2. The lift w has exact order d, so its minimal polynomial over Q is Phi_d, and g(2) = Phi_d(2) h(2) with h(2) a nonzero integer whenever g(2) != 0. (For g = x^d - 1 the formula returns Theorem 1.)

This is the precise sense in which there is no hidden family of closed forms over the integers: a relation such as p | 2^a + 2^b + 1 gives a polynomial that does **not** vanish at w, and then Lemma 1 only ties q_p(2) to the quotient of another base (for example p = 2^a + 3 gives a q_p(2) = q_p(3) + 1/3 mod p).

**Theorem 3 (cofactor rule).** If Phi_d(2) = F G with gcd(F, G) = 1 and p | F, then p is Wieferich iff p^2 | F. In particular p is not Wieferich whenever F < p^2.
*Proof.* p does not divide G, so the p-adic valuations of Phi_d(2) and F agree; apply Theorem 1.

**Corollary 4 (Aurifeuillian exclusion; new in this work as far as I can tell, though elementary).** Let d = 4m with m odd. Then

  2^(2m) + 1 = (2^m - 2^((m+1)/2) + 1)(2^m + 2^((m+1)/2) + 1) = A_m B_m,

and Phi_d(2) = L_d M_d with L_d = gcd(Phi_d(2), A_m), M_d = gcd(Phi_d(2), B_m) coprime and each about sqrt(Phi_d(2)). A prime p of order d divides exactly one of them, and is not Wieferich if that factor is below p^2. For these orders the threshold improves from Phi_d(2) < p^2 to roughly Phi_d(2) < p^4.
*Proof.* A_m B_m = (2^m + 1)^2 - 2^(m+1) = 2^(2m) + 1; A_m and B_m are odd and differ by 2^((m+3)/2), hence coprime. Phi_d(2) divides 2^(2m) + 1. Apply Theorem 3.

- **Why it exists.** In Z[i], 2 = -i(1+i)^2. For d = 4 mod 8 the root of unity i*zeta_d is a square in Q(zeta_d), so 2 - zeta_d = -i((1+i)^2 - eta^2) factors as a difference of squares. This happens at one level only: in Q(zeta_(2^k)), k >= 3, 2 is a unit times a power of 1 - zeta, and that unit is not a root of unity.
- **Data** (`aurif.py`). L_d M_d = Phi_d(2) with gcd 1 checked for every d = 4 mod 8 below 3000. One third of primes have order = 4 mod 8 (0.3333 observed below 10^9). Below 10^9 the rule Phi_d(2) < p^2 excludes 13 primes of such order and Corollary 4 excludes 31 more, so the proved exclusions below 10^9 rise from 68 to 99.
- **A curiosity.** 1093 has order 364 = 4 mod 8, and 1093^2 divides its Aurifeuillian factor, as Theorem 3 requires.

## 2. Large prime factors of Phi_n(2)

**Proposition 5 (exact reformulation).** There are infinitely many non-Wieferich primes iff for infinitely many n the number Phi_n(2) has a prime factor p not dividing n with p^2 not dividing Phi_n(2). Each such n yields a non-Wieferich prime of order exactly n, and different n yield different primes.
*Proof.* Theorem 1, plus the fact that a prime factor of Phi_n(2) not dividing n has order exactly n.

**Proposition 6 (sufficient condition, with a rate).** Let F be Phi_n(2), or L_n or M_n when n = 4 mod 8. If the largest prime factor P of F satisfies P^2 > F, then P is non-Wieferich. If this holds for a set of n of lower density delta, then the number of non-Wieferich primes up to x is at least (delta + o(1)) log2 x.
*Proof.* A prime factor of Phi_n(2) that divides n is at most n, while P > sqrt(F) > n once n is past a small bound; so P has order exactly n and Theorem 3 applies. Finally P <= Phi_n(2) < 2^n, so n <= log2 x covers all such P <= x.

That rate, c log x, is the same order Silverman obtained from the abc conjecture. For a random integer the largest prime factor exceeds the square root with probability ln 2 = 0.69, so the condition is expected to hold for a positive proportion of n; proving it for infinitely many n is open, and the best proved lower bound for the largest prime factor of Phi_n(2) (Stewart) is only slightly larger than n.

**Data** (`phi_factor.py`, PARI, 20 s per number). Pieces of Phi_n(2) for 2 <= n <= 400: 447 pieces, 429 factored completely, 18 unresolved.

| n | Pieces factored | Largest prime factor > square root | Share | Unresolved |
|---|---|---|---|---|
| 2 to 100 | 110 | 101 | 0.92 | 0 |
| 101 to 200 | 112 | 91 | 0.81 | 0 |
| 201 to 300 | 108 | 83 | 0.77 | 5 |
| 301 to 400 | 99 | 78 | 0.79 | 13 |

- Overall 353 of 429 (82 %). The share settles near 0.8, above the 0.69 of random integers, as expected since every prime factor is 1 mod n.
- The only repeated prime factor in all 429 pieces is 1093 (n = 364). So for every fully factored n <= 400, Phi_n(2) is squarefree apart from 1093^2.
- 145 of the primes obtained are larger than 2^64 (up to several hundred bits): these are proved non-Wieferich without being tested. This has no value for a search, because any single prime can be tested directly in a microsecond; its value is only as evidence for the conjecture below.

**Conjecture 7.** The set of n for which the largest prime factor of Phi_n(2) exceeds sqrt(Phi_n(2)) has positive lower density. (By Proposition 6 this would give at least c log x non-Wieferich primes up to x with no appeal to abc.)

## 2a. An unconditional lower bound: primes where the valuation is odd

Write v(p) for the exact power of p dividing 2^(p-1) - 1. Non-Wieferich means v(p) = 1; Wieferich means v(p) >= 2; call p super-Wieferich if v(p) >= 3.

**Lemma 9a.** For squarefree n >= 3, Phi_n(2) = 3 mod 4. For n >= 3 not squarefree, Phi_n(2) = 1 mod 4.
*Proof.* For n >= 2, Phi_n(x) = 1 - mu(n) x + (terms divisible by x^2) with integer coefficients, so Phi_n(2) = 1 - 2 mu(n) mod 4.

**Theorem 10 (unconditional).** Let n >= 3 be squarefree, and suppose n is not of the form r * ord_r(2) with r = 3 mod 4 the largest prime factor of n. Then there is a prime p with ord_p(2) = n and v(p) odd. Consequently

  #{p <= x : v(p) is odd} >= (6/pi^2 - o(1)) log2 x.

*Proof.* Phi_n(2) = r^e * P, where e is 0 or 1, r is the largest prime factor of n (e = 1 exactly when n = r * ord_r(2)), and every prime factor of P has order exactly n. By Lemma 9a and the hypothesis, P = 3 mod 4, so P is not a square and some prime p divides P to an odd power; v(p) is that power because p does not divide (p-1)/n. Different n give different p, and p <= Phi_n(2) < 2^n. Squarefree n have density 6/pi^2; the excluded n number at most pi(y) up to y, one per prime r.

**Corollary 11.** #{p <= x : p non-Wieferich} + #{p <= x : p super-Wieferich} >= (6/pi^2 - o(1)) log2 x. In particular, if only finitely many primes satisfy p^3 | 2^(p-1) - 1, then there are at least (6/pi^2 - o(1)) log2 x = 0.877 ln x non-Wieferich primes up to x.

- **Relation to the literature.** The qualitative statement (finitely many super-Wieferich primes implies infinitely many non-Wieferich primes) is a theorem of Murty and Seguin, proved for general bases in number fields with Siegel's theorem on integral points. For base 2 the congruence mod 4 replaces Siegel's theorem and gives an explicit rate, of the same order log x that Silverman obtained from abc. I found the rate in none of the sources I could access, but I could only read search summaries, so I do not claim priority.
- **How strong is the remaining hypothesis.** Under the random model the expected number of super-Wieferich primes above y is about the sum of 1/p^2, roughly 1/(y ln y): about 10^-21 above 2^64. Neither 1093 nor 3511 is super-Wieferich (checked), and the completed search to 2^64 found no other Wieferich prime, so the hypothesis reduces to: no prime above 2^64 has p^3 | 2^(p-1) - 1.
- **Data** (`odd_valuation.py`). Lemma 9a checked for every n up to 3000. Exceptional n up to 3000: ten (6, 21, 110, 155, 253, 602, 889, 1081, 2265, 2485). Usable n: 1812 of 3000 (0.604, against 6/pi^2 = 0.608). All 226 completely factored pieces with squarefree n <= 400 are squarefree, so there every prime has v(p) = 1.
**Theorem 10a (larger constant).** If n = 4m with m odd and squarefree, then Phi_n(2) = 5 mod 8, so it is again not a square and (outside the density-zero set where the intrinsic prime interferes) some prime of order n has v(p) odd. Together with Theorem 10:

  #{p <= x : v(p) is odd} >= (7/pi^2 - o(1)) log2 x = 1.02 ln x.

*Proof.* Phi_n(2) = Phi_(2m)(4) and Phi_(2m)(x) = 1 - mu(2m) x + (terms divisible by x^2), so Phi_n(2) = 1 +- 4 = 5 mod 8. Such n have density 1/pi^2; squarefree n have density 6/pi^2.

- **Data.** The congruence holds for all 305 such n up to 3000. For the remaining 871 non-squarefree n up to 3000, Phi_n(2) is a quadratic non-residue modulo some prime below 400 in every case, so it is never a square there either. This suggests the constant can be raised to 1 (every n), but a uniform proof needs an argument for Phi_m(2^k) with k >= 3 that I do not have.

**Corollary 10b (other bases, progressions).** (i) Theorem 10 holds verbatim for every base a = 2 mod 4, since Phi_n(a) = 1 - mu(n) a = 3 mod 4 for squarefree n. (ii) For squarefree k, the number of primes p <= x with p = 1 mod k and v(p) odd is at least (c_k - o(1)) log2 x, where c_k = (6/pi^2) times the product of 1/(l+1) over primes l dividing k.
*Proof of (ii).* A prime of order n is 1 mod n. Apply Theorem 10 to squarefree n divisible by k; these have density c_k.

- **What it does not do.** It cannot separate v(p) = 1 from v(p) = 3, 5, ...: no congruence detects "every exponent at least 2". Closing that gap is exactly the missing step.

## 2b. Fibonacci, Lucas and general Lucas sequences

Notation: z(p) is the rank of apparition of p in the Fibonacci sequence, and w(p) the exact power of p dividing F_z(p), equivalently F_(p-(5/p)). Wall-Sun-Sun means w(p) >= 2.

**Theorem 12 (unconditional).** Let q > 3 be prime.
- If q = 5 or 7 mod 12 then F_q = 5 mod 8, so F_q is not a square, and some prime p with z(p) = q has w(p) odd.
- If q = 5, 7 or 11 mod 12 then L_q = 3, 5 or 7 mod 8, so L_q is not a square, and some prime p with z(p) = 2q has w(p) odd.
- More precisely F_q is not a square whenever q is not +-1 mod 24 (use the residue mod 24: three quarters of all primes).

Hence the number of primes p <= x with w(p) odd is at least (3/4 + 3/4 - o(1)) pi(log_phi x) = (3/2 - o(1)) pi(log_phi x). Each such prime is either not a Wall-Sun-Sun prime or satisfies p^3 | F_(p-(5/p)).

*Proof.* F_n and L_n are periodic mod 8 with period 12 and mod 24 with period 24, and the listed residues are not squares. For prime q every prime factor of F_q has rank q; gcd(F_q, L_q) = 1 and every prime factor of L_q has rank 2q (rank divides 2q and is not 1, 2 or q). The valuation in F_(p-(5/p)) equals that in F_z because p does not divide (p-(5/p))/z. Distinct ranks give distinct primes, and p <= F_q or L_q < phi^(q+1).

- **Checked** (`rounds.md`, round 17 and after): the congruences for all primes below 5000; gcd(F_q, L_q) = 1; ranks of small prime factors of L_q.
- **Why not a positive proportion of all n.** For squarefree n prime to 6 the primitive part of F_n is 5^S mod 8 with S = -(1/2) * prod over primes l | n of (psi(l) - 1), psi the character mod 12 that is -1 on +-5. S is odd only when n is prime. So mod 8 sees prime indices only; for base 2 the analogous computation (mod 4) works for every squarefree n, which is why Theorem 10 has rate log x and this one has rate log x / log log x.

**Theorem 13 (general Lucas sequences; same proof).** Let U_n = P U_(n-1) - Q U_(n-2), U_0 = 0, U_1 = 1, and let m be a modulus prime to Q with U mod m of period T. If r is prime to T and U_r mod m is a unit that is not a square, then for every prime q = r mod T some primitive prime factor of U_q has odd multiplicity. `lucas_general.py` finds such classes for:

| Sequence | Share of prime indices covered | Modulus |
|---|---|---|
| Fibonacci (1, -1) | 3/4 | 24 |
| Pell (2, -1) | 1/2 | 8 |
| Jacobsthal (1, -2) | 1/2 | 3 |
| (3^n - 1)/2 | 1/2 | 8 |
| (5^n - 1)/4 | 3/4 | 8 |
| U(4, 1) | 3/4 | 24 |
| U(1, -3) | 3/4 | 40 |
| 3^n - 2^n | none found | |

In each covered case: infinitely many primes whose multiplicity at their rank is odd, unconditionally.

## 2c. Wall-Sun-Sun: exact exclusions and small ranks

Let Phi^F_n denote the primitive part of F_n (the product of F_d^mu(n/d) over d | n).

**Theorem 14 (characterisation and cofactor rule).** A prime p with rank z is Wall-Sun-Sun iff p^2 | Phi^F_z. If Phi^F_z = F * G with gcd(F, G) = 1 and p | F, then p is Wall-Sun-Sun iff p^2 | F; so p is not Wall-Sun-Sun whenever F < p^2.
*Proof.* As Theorems 1 and 3: the valuation of p in F_(p-(5/p)) equals that in F_z, and the non-primitive factors F_d (d | z, d < z) are prime to p.

**Corollary 15 (Aurifeuillian exclusion for Fibonacci).** For odd n, L_(5n) = L_n (5F_n^2 - 5F_n + 1)(5F_n^2 + 5F_n + 1) (Lucas), and this splits Phi^F_(10n) into two coprime pieces of about half the size. A prime of rank 10n is not Wall-Sun-Sun if the piece it divides is below p^2.

**Data** (`wss.py`).
- The split is exact and coprime for every n = 10 mod 20 below 3000. 13.9 % of primes have rank = 10 mod 20.
- Below 10^9 the basic rule excludes 96 primes and the Aurifeuillian pieces 23 more: 119 proved non-Wall-Sun-Sun primes without testing. As for base 2, this is negligible for a search.
- The primitive part of F_n is completely factored here for every n < 383 (597 of 626 pieces up to n = 600) and has no repeated primitive prime factor. So a Wall-Sun-Sun prime of any size has rank at least 383, with no reliance on a search bound. (Published tables factor F_n completely up to n = 1000, which would push this further.)
- The largest prime factor of a piece exceeds its square root in 490 of 597 cases (0.82), the same proportion as for Phi_n(2).

## 3. Equidistribution

**Proposition 8 (what is provable: averaging over the base).** For a prime p and A >= 1, the number of 1 <= a <= A prime to p with q_p(a) = 0 is A(p-1)/p^2 + O(p). Hence for A >= x^2 the average over bases a <= A of the number of base-a Wieferich primes up to x is log log x + O(1).
*Proof.* q_p(a) = 0 iff a mod p^2 lies in the subgroup of order p - 1 of (Z/p^2)^*; count residues over complete periods of length p^2 and sum over p <= x.

- This is the rigorous core of the 1/p heuristic. It needs the base to range up to x^2.
- The Riemann hypothesis for Dirichlet L-functions (reported proved in November 2026) gives square-root cancellation in the character sums behind this count, but the main term A/p only dominates the error sqrt(A) once A exceeds about p^2, so the admissible range of bases does not shrink. For a single base nothing follows.
- The structural obstacle: Artin-type theorems work because "2 has index divisible by k mod p" is a Frobenius condition in the fixed field Q(zeta_k, 2^(1/k)). By Theorem 1, "p is Wieferich" is the condition that a prime above p divides 2 - zeta_d **twice**, with d depending on p. That is a statement about ramification-like multiplicity in a field that changes with p, not about a Frobenius class in a fixed field, so no Chebotarev argument applies.

## 3a. What the Riemann-hypothesis results add (checked 2 December 2026)

Status, from web search (not independently verified by me):

| Statement | Status reported |
|---|---|
| RH and GRH for Dirichlet L-functions (Alpoge) | Lean proof, certified by the Lean FRO and Mathlib Initiative on 21 November 2026 |
| ERH for Dedekind zeta functions of totally real and CM fields (Axiom Math, 29 November 2026) | Lean code that imports three published theorems as axioms (averaged Colmez, Brumer-Stark, dyadic units); conditional on those |
| GRH for all Hecke L-functions (Masullo manuscript) | Not verified; formalisation projects report several hundred false or imprecise statements and an explicit counterexample to one bound |

Consequences for this problem:

- **Artin-type results are still not unconditional.** Hooley's theorem on the index of 2 needs the Riemann hypothesis for the Kummer fields Q(zeta_k, 2^(1/k)). For k >= 3 these are neither totally real nor CM, and their zeta functions factor into Hecke L-functions over Q(zeta_k), which only the unverified manuscript claims.
- **Even with full ERH nothing follows for Wieferich primes.** ERH would make the distribution of the index of 2 a theorem (the densities I measured in H34 and H36) and give the Murata-Pomerance bound, largest prime factor of 2^n - 1 above n^(4/3)/log log n for almost all n. Proposition 6 needs that factor above 2^(phi(n)/2); the gap is exponential. And knowing that Phi_n(2) has a prime factor near n^(4/3) does not help, because whether that prime divides Phi_n(2) once or twice is the Wieferich question itself.

**Proposition 9 (small non-Wieferich base; uses GRH for Dirichlet L-functions).** For every odd prime p there is a prime l < 8 log^2 p with q_p(l) != 0. Hence for every x there is a prime l < 8 log^2 x to which at least pi(x)/pi(8 log^2 x) of the primes up to x are non-Wieferich.
*Proof.* The kernel of q_p is a proper subgroup of (Z/p^2)^*. Under GRH the least positive integer outside a proper subgroup of (Z/m)^* is below 2 log^2 m (Bach), and that integer is prime because the subgroup is closed under multiplication. Take m = p^2, then use the pigeonhole principle over the primes l.
*Remark.* The base l depends on x, so this says nothing about base 2. An unconditional bound of the same type with a slightly smaller exponent is in the literature (Bourgain, Ford, Konyagin, Shparlinski), so GRH adds only the explicit constant here.

**Heuristic for Conjecture 7.** Treat Phi_n(2) as a random integer N of its size with no prime factor below n. Then the chance that its largest prime factor exceeds sqrt(N) is about

  ln(2(1 - ln n/ln N)) + e^gamma ln n/ln N,

which tends to ln 2 = 0.693 as n grows and equals about 0.73 for n near 300, against 0.77 to 0.79 observed (factors are 1 mod n, which is sparser still). So the predicted density in Conjecture 7 is ln 2.

## 3b. Why the function-field proof does not transfer

- Over function fields the analogous finiteness and infinitude statements are proved by applying a derivation: it kills p-th powers, so a vanishing Fermat-type quotient forces a derivative to vanish at the place, which can happen only finitely often (Voloch; more recent work for Drinfeld modules). Voloch notes that this analogy would suggest finitely many Wieferich primes over Z, while the random model suggests log log x; the two guides disagree.
- Over Z the only substitute is Buium's p-derivation delta_p(a) = (a - a^p)/p, and delta_p(2) = -2 q(p) mod p: the Fermat quotient **is** the derivative. But delta_p depends on p; there is no single derivation of Z whose reduction is delta_p for all p. The abc conjecture is the standard stand-in for that missing global derivative, which is why every infinitude result for non-Wieferich primes goes through abc or, as in section 2a, stops one step short.

## 4. What this does and does not give

- Proved here: Theorem 2 (uniqueness of the closed form), Corollary 4 (Aurifeuillian exclusion), Propositions 5 and 6 (exact reformulation and rate), Theorem 10 and Corollary 11 (unconditional log x lower bound for primes of odd valuation), with supporting data.
- Effect on a search: none of practical size. The exclusions remain at most two primes per order (one per coprime piece).
- The real breakthrough would be Conjecture 7 for infinitely many n. That is a problem about large prime factors of cyclotomic values, and it does not depend on how many primes have been tested, so neither more CPU nor a GPU moves it.

## Reproduce

```
python3 aurif.py                 # needs data/explore.u32 and data/feat.u32
pip install cypari2
python3 phi_factor.py 400 20     # writes phi_factor.json (about 15 minutes)
python3 odd_valuation.py         # checks Lemma 9a and the exceptional set
```
