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

## 3. Equidistribution

**Proposition 8 (what is provable: averaging over the base).** For a prime p and A >= 1, the number of 1 <= a <= A prime to p with q_p(a) = 0 is A(p-1)/p^2 + O(p). Hence for A >= x^2 the average over bases a <= A of the number of base-a Wieferich primes up to x is log log x + O(1).
*Proof.* q_p(a) = 0 iff a mod p^2 lies in the subgroup of order p - 1 of (Z/p^2)^*; count residues over complete periods of length p^2 and sum over p <= x.

- This is the rigorous core of the 1/p heuristic. It needs the base to range up to x^2.
- The Riemann hypothesis for Dirichlet L-functions (reported proved in November 2026) gives square-root cancellation in the character sums behind this count, but the main term A/p only dominates the error sqrt(A) once A exceeds about p^2, so the admissible range of bases does not shrink. For a single base nothing follows.
- The structural obstacle: Artin-type theorems work because "2 has index divisible by k mod p" is a Frobenius condition in the fixed field Q(zeta_k, 2^(1/k)). By Theorem 1, "p is Wieferich" is the condition that a prime above p divides 2 - zeta_d **twice**, with d depending on p. That is a statement about ramification-like multiplicity in a field that changes with p, not about a Frobenius class in a fixed field, so no Chebotarev argument applies.

## 4. What this does and does not give

- Proved and new here: Theorem 2 (uniqueness of the closed form), Corollary 4 (Aurifeuillian exclusion), Propositions 5 and 6 (exact reformulation and rate), with supporting data.
- Effect on a search: none of practical size. The exclusions remain at most two primes per order (one per coprime piece).
- The real breakthrough would be Conjecture 7 for infinitely many n. That is a problem about large prime factors of cyclotomic values, and it does not depend on how many primes have been tested, so neither more CPU nor a GPU moves it.

## Reproduce

```
python3 aurif.py                 # needs data/explore.u32 and data/feat.u32
pip install cypari2
python3 phi_factor.py 400 20     # writes phi_factor.json (about 15 minutes)
```
