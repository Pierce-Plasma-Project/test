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
