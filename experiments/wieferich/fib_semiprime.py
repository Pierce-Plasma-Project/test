"""Composite indices for the Fibonacci odd-valuation theorem.
F_d mod 7 has period 16, and for odd d the value is a quadratic non-residue mod 7 exactly when d mod 16 is in S = {5, 7, 9, 11}.
For squarefree odd n the primitive part Phi^F_n = prod F_d^mu(n/d) is a non-residue mod 7 iff the number of divisors d of n
with d mod 16 in S is odd.  S is not a coset of a subgroup of (Z/16)^*, so this can happen for composite n.
Check the rule against direct computation, and measure how many n it (and other moduli) certify."""
import math, collections
from odd_valuation import mu
NMAX = 6000; F = [0, 1]
for i in range(2, NMAX + 1): F.append(F[-1] + F[-2])
def prim(n):
    num = den = 1
    for d in range(1, n + 1):
        if n % d == 0:
            m = mu(n // d)
            if m == 1: num *= F[d]
            elif m == -1: den *= F[d]
    return num // den
S = {5, 7, 9, 11}
assert all((pow(F[d] % 7, 3, 7) == 6) == (d % 16 in S) for d in range(1, 400, 2))
def rule(n): return sum(1 for d in range(1, n + 1) if n % d == 0 and d % 16 in S) % 2 == 1
def omega(n):
    c = 0; f = 2
    while f * f <= n:
        if n % f == 0:
            c += 1
            while n % f == 0: n //= f
        f += 1
    return c + (n > 1)
mism = 0; byom = collections.Counter(); tot = collections.Counter(); squares = []
moduli = [m for m in range(3, 200) if all(m % d for d in range(2, int(m ** 0.5) + 1))]
anycert = collections.Counter()
for n in range(15, NMAX + 1, 2):
    if mu(n) == 0: continue
    P = prim(n); w = omega(n); tot[w] += 1
    nr7 = pow(P % 7, 3, 7) == 6
    mism += nr7 != rule(n); byom[w] += nr7
    r = math.isqrt(P)
    if r * r == P: squares.append(n)
    anycert[w] += any(P % m and pow(P % m, (m - 1) // 2, m) == m - 1 for m in moduli)
print('rule vs direct computation mod 7, odd squarefree n up to', NMAX, ': mismatches', mism)
print('primitive parts that are perfect squares:', squares)
for w in sorted(tot): print(f'   omega(n) = {w}: {tot[w]:5d} indices; certified non-square by mod 7: {byom[w]:5d} ({byom[w]/tot[w]:.3f}); by some prime modulus below 200: {anycert[w]:5d} ({anycert[w]/tot[w]:.3f})')
# which residue pairs (q1 mod 16, q2 mod 16) are certified for semiprimes
good = sorted({(a, b) for a in range(1, 16, 2) for b in range(a, 16, 2) if sum(1 for d in (a, b, a * b % 16) if d in S) % 2 == 1})
print('semiprime classes (q1 mod 16, q2 mod 16) certified by mod 7:', good, f'-> {sum(2 if a != b else 1 for a, b in good)} of 64 ordered pairs')
