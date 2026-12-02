"""Check of Theorem 10 (math_notes.md): for squarefree n >= 3, Phi_n(2) = 3 mod 4, hence not a square, hence some prime
divides it to an odd power.  Outside the exceptional n (n = r * ord_r(2) with r = 3 mod 4 the largest prime factor of n,
where the intrinsic prime r could be the only odd-exponent prime) that prime has order exactly n."""
import math, json
from exact_exclusion import phi2
def mu(n):
    m = 1; f = 2
    while f * f <= n:
        if n % f == 0:
            n //= f
            if n % f == 0: return 0
            m = -m
        f += 1
    return -m if n > 1 else m
def order2(r):
    o, x = 1, 2 % r
    while x != 1: x = x * 2 % r; o += 1
    return o
N = 3000; bad = 0; sqf = 0; exc = []
for n in range(3, N + 1):
    P = phi2(n)
    if mu(n) != 0:
        sqf += 1; bad += P % 4 != 3
        r = max(f for f in range(2, n + 1) if n % f == 0 and all(f % g for g in range(2, int(f ** 0.5) + 1)))
        if r > 2 and P % r == 0:
            assert order2(r) * r == n and (P // r) % r != 0
            if r % 4 == 3: exc.append(n)
    else: assert P % 4 == 1
print(f'\nsquarefree n in [3,{N}]: {sqf}; Phi_n(2) = 3 mod 4 fails for {bad}; non-squarefree n all give 1 mod 4')
print(f'exceptional n (intrinsic prime r = 3 mod 4): {len(exc)}  e.g. {exc[:10]}')
for y in (100, 1000, 3000):
    g = sum(1 for n in range(3, y + 1) if mu(n) != 0 and n not in exc); print(f'  n <= {y}: usable n = {g}  ({g / y:.4f}; 6/pi^2 = {6 / math.pi ** 2:.4f})')
# consistency with the complete factorisations of phi_factor.json
r = [x for x in json.load(open('phi_factor.json')) if x['status'] == 'ok']
print('fully factored pieces with n squarefree:', sum(1 for x in r if mu(x['n']) != 0), ' of which squarefree (all exponents 1):', sum(1 for x in r if mu(x['n']) != 0 and x['squarefree']))
