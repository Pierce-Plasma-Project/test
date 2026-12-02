"""Round 2: Theorem 10 for other bases.  For a = 2 mod 4 and squarefree n >= 3, Phi_n(a) = 1 - mu(n) a = 3 mod 4.
Round 3: evidence for the hypothesis of Corollary 11 (no large super-Wieferich primes): count pairs (a, p), 2 <= a <= 100,
p < 10^6, p not dividing a, with p^3 | a^(p-1) - 1, and compare with the random-model expectation sum 1/p^2 per base;
same for p^2 (Wieferich pairs, expectation sum 1/p)."""
import math
from odd_valuation import mu
def cyclo_val(n, a):
    num = den = 1
    for d in range(1, n + 1):
        if n % d == 0:
            m = mu(n // d)
            if m == 1: num *= a ** d - 1
            elif m == -1: den *= a ** d - 1
    return num // den
bad = 0; cnt = 0
for a in (2, 6, 10, 14, 18, 22):
    for n in range(3, 400):
        if mu(n) != 0: cnt += 1; bad += cyclo_val(n, a) % 4 != 3
print(f'Round 2: Phi_n(a) = 3 mod 4 for a = 2 mod 4, squarefree n: {cnt} cases, failures {bad}')
N = 10**6; sv = bytearray([1]) * N; sv[0] = sv[1] = 0
for i in range(2, 1000):
    if sv[i]: sv[i * i::i] = bytearray(len(sv[i * i::i]))
ps = [i for i in range(2, N) if sv[i]]
w2 = w3 = 0; e2 = e3 = 0.0; supers = []
for p in ps:
    p2, p3 = p * p, p * p * p
    for a in range(2, 101):
        if a % p == 0: continue
        e2 += 1 / p; e3 += 1 / p2
        r = pow(a, p - 1, p3)
        if r % p2 == 1:
            w2 += 1
            if r == 1: w3 += 1; supers.append((a, p))
print(f'Round 3: bases 2..100, primes below 1e6')
print(f'  Wieferich pairs (p^2): observed {w2}, expected {e2:.1f}, z = {(w2 - e2) / math.sqrt(e2):+.2f}')
print(f'  super-Wieferich pairs (p^3): observed {w3}, expected {e3:.1f}, z = {(w3 - e3) / math.sqrt(e3):+.2f}')
print('  super pairs with p >= 5:', [t for t in supers if t[1] >= 5])
big = sum(1 / (p * p) for p in ps if p > 1000) * 99; print(f'  expected super pairs with p > 1000: {big:.4f}; observed: {sum(1 for t in supers if t[1] > 1000)}')
