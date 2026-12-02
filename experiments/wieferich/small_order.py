"""Unconditional statement about Wieferich primes of ANY size with small multiplicative order.
A Wieferich prime p with ord_p(2) = d satisfies p^2 | Phi_d(2).  All primes below 1e10 were tested here (only 1093, 3511),
so a further one must exceed 1e10.  Remove from Phi_d(2) every prime factor below 1e9 (taken from the stored orders) to get
the cofactor C_d, all of whose prime factors exceed 1e9.  If C_d < 1e20, or C_d < 1e29 and C_d is not a square
(p^2 r with p > 1e10, r > 1e9 would exceed 1e29), then no unknown Wieferich prime has order d."""
import numpy as np, wf, math
from collections import defaultdict
from exact_exclusion import phi2            # prints its own summary on import
d = wf.load(); p = d['p'].astype(np.int64); idx = np.array(wf.feats()[:, 0]).astype(np.int64); o = (p - 1) // idx
DMAX = 2000; by = defaultdict(list)
for j in np.nonzero(o <= DMAX)[0].tolist(): by[int(o[j])].append(int(p[j]))
for small, od in ((3, 2), (5, 4), (7, 3)): by[od].append(small)
cert = {}; 
for dd in range(1, DMAX + 1):
    C = phi2(dd)
    for q in by[dd]:
        while C % q == 0: C //= q
    for q in (2, 3, 5, 7):                       # intrinsic (non-primitive) factors are not in the order table
        while C % q == 0 and q not in by[dd]: C //= q
    r = math.isqrt(C)
    cert[dd] = C < 10**20 or (C < 10**29 and r * r != C)
first_fail = next(dd for dd in range(1, DMAX + 1) if not cert[dd])
print(f'\norders d <= {DMAX} certified free of unknown Wieferich primes: {sum(cert.values())}')
print(f'every d < {first_fail} is certified  (first uncertified order: {first_fail}, phi = {sum(1 for k in range(1, first_fail + 1) if math.gcd(k, first_fail) == 1)})')
print('largest certified d:', max(k for k, v in cert.items() if v))
print('=> unconditionally: a Wieferich prime other than 1093 and 3511 has ord_p(2) >=', first_fail, '(orders of the known ones: 364 and 1755)')
