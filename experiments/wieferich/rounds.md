# Ten further rounds (literature and mathematics)

Each round is one distinct attempt. "Result" says plainly what came out. Proofs referred to are in `math_notes.md`.

| # | Kind | Attempt | Result |
|---|---|---|---|
| 1 | Maths | Make "Phi_n(2) is never a square" uniform, to raise the constant in the odd-valuation bound from 7/pi^2 to 1. Searched for a rule choosing j with Jacobi symbol (Phi_n(2) / Phi_j(2)) = -1 (`r1_nonsquare.py`) | Every one of the 434 remaining n up to 1500 has a certificate with j <= 60, but no single j works for a whole class (n = 0 mod 8, 9, 25, 49); the symbol behaves like a coin flip. No uniform proof found |
| 2 | Maths | Does the mod 4 argument extend to other bases? | Yes: for every base a = 2 mod 4 and squarefree n >= 3, Phi_n(a) = 3 mod 4 (checked on 1,446 cases, `r23_bases.py`). So the odd-valuation theorem holds for bases 2, 6, 10, 14, ... |
| 3 | Data | Is the hypothesis of Corollary 11 (finitely many primes with p^3 dividing a^(p-1) - 1) plausible? Counted such pairs for bases 2..100, p < 10^6 | 24 pairs against 27.4 expected (z = -0.64), all with small p: the largest is (68, 113). Expected number with p > 1000 is 0.013; none observed |
| 4 | Literature | Algebraic reformulations: class numbers, Iwasawa theory, p-rationality | Known links: a real quadratic field is p-rational iff p is non-Wieferich to the base of its fundamental unit; papers of Friedman and on a "mod p Leopoldt conjecture" connect Wieferich's criterion to Iwasawa theory. These translate the question; none gives a criterion decidable without computing the quotient |
| 5 | Literature | Any unconditional upper bound on the number of Wieferich primes up to x | None found. Not even density zero is proved. Only bounds on the least base a with q_p(a) != 0 exist |
| 6 | Literature | Competing heuristics | Two predictions disagree. Random model: probability 1/p, about log log x Wieferich primes, infinitely many. Gras (binomial law plus Borel-Cantelli) and Voloch's function-field analogy: finitely many per base |
| 7 | Data | Test the two heuristics (`r7_models.py`) | Bases 2, 3, 5, 7 with 1000 <= p < 10^9: 7 Wieferich pairs against 4.38 expected under 1/p, including one at p = 53,471,161. The 25 prime bases below 100 with 101 <= p < 10^6: 19 against 27.1, spread over all four decades. The data follow the 1/p law out to the largest p available and do not thin out the way a finitely-many model requires; they cannot exclude a slow deviation |
| 8 | Maths | Extend the certificate "no Wieferich prime of any size with small order" using the complete factorisations | Phi_n(2) is completely factored for every n <= 226 and is squarefree. So, with no reliance on any search bound, a Wieferich prime other than 1093 has ord_p(2) >= 227 (previously 101). For n <= 400 the only repeated factor is 1093 (n = 364); 18 orders between 227 and 397 are unresolved |
| 9 | Maths | Arithmetic progressions | Primes of order n are 1 mod n, so restricting Theorem 10 to squarefree multiples of k gives: for squarefree k, at least (c_k - o(1)) log2 x primes p <= x with p = 1 mod k and odd valuation, c_k = (6/pi^2) * prod over primes l dividing k of 1/(l+1). Densities checked for k = 3, 5, 7, 15, 105. This is an unconditional counterpart (for odd valuation) of the Graves-Murty abc result |
| 10 | Literature | Friedman's Iwasawa-theoretic criterion and the Q(sqrt 2) case | Could not read the statements in full. From summaries: the p-adic regulator of the unit is its p-adic logarithm, and non-vanishing mod p is the non-Wieferich condition; this is the same quantity in different language |

## What changed after these rounds

- Proved additions: the odd-valuation theorem for all bases a = 2 mod 4 (round 2), in arithmetic progressions (round 9), and the small-order certificate up to 226 (round 8).
- Evidence: the 1/p law holds across bases and sizes (rounds 3 and 7); no large super-Wieferich pair exists in the range tested.
- Unchanged: no proof that infinitely many primes are non-Wieferich, no upper bound on Wieferich primes, no rule that removes primes from a search.

# Rounds 11 to 20

| # | Kind | Attempt | Result |
|---|---|---|---|
| 11 | Maths | Uniform non-square certificate for Phi_n(2) with a modulus tied to n (`r11_symbols.py`): Jacobi symbols against 2^b +- 1 for b = n+-1, n+-2, 2n+-1, n/rad, rad, n/2, n/3 | The structured choices give +1 always (b = n-1, n+1, 2n-1, 2n+1 with modulus 2^b - 1: 347 of 347) or almost always; the others split about evenly. No rule. The constant stays at 7/pi^2 |
| 12 | Maths | List the primes just above 2^64 that the proved cofactor rule removes from a search | For orders up to 226 (all completely factored): none in (2^64, 2^66). Only pieces of Phi_n(2) with 129 to 132 bits could give one, and there are 15 such pieces in all. So the proved rule removes at most 15 of about 1.2*10^18 primes in that range |
| 13 | Literature | Fibonacci analogue (Wall-Sun-Sun primes) | No Wall-Sun-Sun prime is known (searched to 2^64). Infinitely many non-WSS primes is known only under abc. A November 2026 preprint (arXiv 2611.20650) proves, under abc, that almost every index has a primitive divisor of multiplicity one in a Lucas sequence |
| 14 | Data | Base aspect: for each prime 1000 <= p < 30000, count integers 1 < a < p with q_p(a) = 0 (`r12_17.py`) | Mean 1.016, variance 1.096, counts 1133 / 1129 / 547 / 198 / 55 for 0 to 4 against Poisson(1) 1132 / 1132 / 566 / 189 / 47, plus a tail (10 and 11 solutions) from primes where a small base and all its powers vanish. So the count is Poisson with multiplicative clustering, which is the feature Gras's heuristic turns on; the mean still matches 1/p per base |
| 15 | Maths | Is "only two below 2^64" surprising? | Expected number among odd primes below 2^64 is ln ln 2^64 + M - 1/2 = 3.55 (M the Mertens constant). Probability of two or fewer: 0.31. Not surprising |
| 16 | Literature | Any search beyond 2^64, or current limits for other bases | Nothing beyond 2^64 for base 2 (Wieferich@Home 2007-2016, PrimeGrid finished December 2022). No table of current limits for bases 3, 5, 7 surfaced |
| 17 | Maths | Does the odd-valuation idea work for Fibonacci numbers? | Yes for prime indices: F_q = 5 mod 8 for every prime q = 5 or 7 mod 12 (Pisano period mod 8 is 12; checked for the 341 such primes below 5000). See Theorem 12 below. For composite squarefree n no congruence class mod 24 forces a non-square |
| 18 | Literature | Powerful terms in Lucas sequences | Finitely many powerful terms is known only under abc (Ribenboim-Walsh). Unconditionally only perfect powers are controlled (Petho; Shorey-Stewart). Same wall as for 2^n - 1 |
| 19 | Maths | Explicit form of the odd-valuation bound, no o(1) | For every 100 <= L <= 200000 the number of usable n <= L is at least 6L/pi^2 - 0.53 sqrt(L) (58 exceptional n in that range). So for x = 2^L in that range: at least 0.6079 L - 0.53 sqrt(L) primes up to x with odd valuation |
| 20 | Synthesis | What the twenty rounds add up to | See below |

**Theorem 12 (Fibonacci analogue, unconditional).** For every prime q = 5 or 7 mod 12 there is a prime p whose rank of apparition is q and for which the exact power of p dividing F_q, equivalently F_(p-(5/p)), is odd. Hence at least (1/2 - o(1)) pi(log_phi x) primes p <= x have odd Fibonacci valuation: each is either not a Wall-Sun-Sun prime or satisfies p^3 | F_(p-(5/p)).
*Proof.* F_n mod 8 has period 12 and F_5 = 5, F_7 = 13 = 5 mod 8, so F_q = 5 mod 8, which is not a square. For q prime every prime factor of F_q has rank of apparition q, and its valuation in F_(p-(5/p)) equals its valuation in F_q because p does not divide (p-(5/p))/q. Distinct q give distinct p, and p <= F_q < phi^q.

## Synthesis after twenty rounds

- **Proved:** the closed form is unique; the Aurifeuillian exclusion; an unconditional lower bound of order log x (constant 7/pi^2, explicit for moderate x) for primes of odd valuation, valid for all bases 2 mod 4 and in progressions; the Fibonacci analogue for prime indices; no Wieferich prime of any size other than 1093 has order below 227.
- **Supported by data:** the 1/p law for the zero of q_p(a) across bases and across nine decades of p; no large prime with p^3 dividing a^(p-1) - 1.
- **Shown not to work:** every attempt at a uniform non-square proof beyond the 2-adic cases (rounds 1, 11); every route from odd valuation to valuation exactly one.
- **The wall, stated once:** in all three settings examined (2^n - 1, Lucas sequences, function-field analogies) the step from "not a square" to "not powerful" is known only under abc. That step is the breakthrough, and none of these rounds reached it.
- **For a search:** the proved rules remove at most 15 primes between 2^64 and 2^66. Nothing here shortens the search.


# After round 20: Wall-Sun-Sun and general Lucas sequences

| Item | Result |
|---|---|
| Lucas numbers | L_q is not a square for primes q = 5, 7, 11 mod 12, and F_q is not a square unless q = +-1 mod 24. Count of primes with odd Fibonacci valuation rises to (3/2 - o(1)) pi(log_phi x) |
| Why prime indices only | Explicit formula for the primitive part mod 8 shows composite squarefree indices always give 1 mod 8 |
| General Lucas sequences | The same argument covers Pell, Jacobsthal, (3^n-1)/2, (5^n-1)/4 and others (`lucas_general.py`); no class found for 3^n - 2^n |
| Exact exclusions for Wall-Sun-Sun | Cofactor rule plus the Aurifeuillian factorisation of L_(5n): 119 primes below 10^9 proved non-Wall-Sun-Sun without testing (`wss.py`) |
| Small ranks | No Wall-Sun-Sun prime of any size has rank below 383 (complete factorisations computed here) |
| Literature | A November 2026 preprint (arXiv 2611.20650) proves multiplicity-one results for Lucas sequences only under abc and states that squarefreeness of prime-index Fibonacci numbers is open; published tables factor F_n completely to n = 1000 |
