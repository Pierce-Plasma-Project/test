"""Round 11: n-dependent moduli.  For n not covered by the mod 4 / mod 8 theorems, compute the Jacobi symbol
(Phi_n(2) / 2^b - 1) and (Phi_n(2) / 2^b + 1) for b tied to n, and see whether any choice is always -1 or follows a rule."""
import math, collections
from exact_exclusion import phi2
from odd_valuation import mu
from r1_nonsquare import jacobi
def rad(n):
    r = 1; f = 2
    while f * f <= n:
        if n % f == 0:
            r *= f
            while n % f == 0: n //= f
        f += 1
    return r * (n if n > 1 else 1)
rem = [n for n in range(9, 1201) if mu(n) == 0 and not (n % 8 == 4 and mu(n // 4) != 0)]
choices = {'n-1': lambda n: n - 1, 'n+1': lambda n: n + 1, 'n-2': lambda n: n - 2, 'n+2': lambda n: n + 2, '2n-1': lambda n: 2 * n - 1, '2n+1': lambda n: 2 * n + 1,
           'n/rad': lambda n: n // rad(n), 'rad': rad, 'n/rad+1': lambda n: n // rad(n) + 1, 'n/2': lambda n: n // 2 if n % 2 == 0 else 0, 'n/3': lambda n: n // 3 if n % 3 == 0 else 0}
print('\nremaining n:', len(rem))
for nm, f in choices.items():
    for sg in (-1, 1):
        c = collections.Counter()
        for n in rem:
            b = f(n)
            if b < 2: c['n/a'] += 1; continue
            M = 2 ** b + sg; P = phi2(n)
            c[jacobi(P, M) if math.gcd(P, M) == 1 else 0] += 1
        print(f'  modulus 2^({nm}) {"+" if sg > 0 else "-"} 1:  symbol -1: {c[-1]:4d}   +1: {c[1]:4d}   gcd>1: {c[0]:4d}   n/a: {c["n/a"]}')
# structural reason fixed moduli fail: values of Phi_n at roots of unity
ones = 0; tot = 0
for n in rem:
    for l, o in ((7, 3), (31, 5), (127, 7), (73, 9), (89, 11)):
        if math.gcd(n, o) == 1: tot += 1; ones += phi2(n) % l == 1
print(f'Phi_n(2) mod l for l in (7, 31, 127, 73, 89) with gcd(n, ord_l(2)) = 1: equal to 1 in {ones} of {tot} cases')
