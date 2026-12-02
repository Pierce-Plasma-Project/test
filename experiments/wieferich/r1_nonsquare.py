"""Round 1: look for a uniform certificate that Phi_n(2) is not a square when n is neither squarefree nor 4*(odd squarefree).
Write n = m*k, m = rad(n), so Phi_n(2) = Phi_m(2^k), k >= 3.  For each such n find the 'structured' moduli N' = Phi_j(2)
(j small) for which the Jacobi symbol (Phi_n(2) / Phi_j(2)) is -1, and look for a rule j = f(n)."""
import math, collections
from exact_exclusion import phi2
from odd_valuation import mu
def jacobi(a, n):
    a %= n; r = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5): r = -r
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3: r = -r
        a %= n
    return r if n == 1 else 0
PH = {j: phi2(j) for j in range(2, 61)}
rows = []; nocert = []
for n in range(3, 1501):
    if mu(n) != 0 or (n % 8 == 4 and mu(n // 4) != 0): continue
    P = phi2(n); js = [j for j in range(2, 61) if math.gcd(P, PH[j]) == 1 and PH[j] > 1 and jacobi(P, PH[j]) == -1]
    if not js: nocert.append(n)
    rows.append((n, js[:6]))
print('remaining n up to 1500:', len(rows), ' without a certificate Phi_j(2), j <= 60:', nocert[:20], len(nocert))
first = collections.Counter(r[1][0] for r in rows if r[1]); print('most common smallest j:', first.most_common(12))
# is there a rule in terms of v2(n), n mod small numbers?
for cond, name in ((lambda n: n % 8 == 0, 'n = 0 mod 8'), (lambda n: n % 9 == 0, 'n = 0 mod 9'), (lambda n: n % 25 == 0, 'n = 0 mod 25'), (lambda n: n % 49 == 0, 'n = 0 mod 49')):
    sub = [r for r in rows if cond(r[0])]; c = collections.Counter(j for r in sub for j in r[1][:6])
    full = [j for j, v in c.items() if v == len(sub)]
    print(f'{name}: {len(sub)} values; j that works for ALL of them: {sorted(full)[:8]}; best coverage: {c.most_common(3)}')
