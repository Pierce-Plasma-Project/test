"""Rounds 12, 14, 17, 19."""
import math, cypari2, collections
from exact_exclusion import phi2
from odd_valuation import mu
pari = cypari2.Pari(); pari.allocatemem(10**9, silent=True)
# ---- Round 12: primes between 2^64 and 2^66 that are PROVED non-Wieferich by the cofactor rule (pieces of Phi_n(2), n <= 226: all fully factorable)
found = []
for n in range(2, 227):
    P = phi2(n)
    if n % 8 == 4:
        m = n // 4; g = math.gcd(P, 2 ** m - 2 ** ((m + 1) // 2) + 1); pcs = [g, P // g]
    else: pcs = [P]
    for F in pcs:
        if F < 2 ** 128: continue                      # need a prime above 2^64 with p^2 > F
        f = pari(f'factor({F})'); big = max(int(x) for x in f[0])
        if big * big > F and 2 ** 64 < big < 2 ** 66: found.append((n, big))
print(f'Round 12: primes in (2^64, 2^66) proved non-Wieferich by the cofactor rule, orders up to 226: {len(found)}')
for n, b in found: print(f'   order {n}: {b}')
print(f'   primes in (2^64, 2^66) in total: about {2**66/ (65.5*math.log(2)) - 2**64/(64*math.log(2)):.2e}')
# ---- Round 14: how many integers 1 < a < p have q_p(a) = 0?  (base aspect; multiplicative clustering)
N = 30000; sv = bytearray([1]) * N; sv[0] = sv[1] = 0
for i in range(2, 180):
    if sv[i]: sv[i * i::i] = bytearray(len(sv[i * i::i]))
ps = [i for i in range(1000, N) if sv[i]]; cnt = collections.Counter(); tot = sq = 0; prim = collections.Counter()
for p in ps:
    p2 = p * p; sol = [a for a in range(2, p) if pow(a, p - 1, p2) == 1]; k = len(sol); cnt[k] += 1; tot += k; sq += k * k
    s = set(sol); gens = [a for a in sol if not any(b != a and a % b == 0 and (a // b) in s for b in sol)]   # not a product of two smaller solutions
    prim[len(gens)] += 1
n = len(ps); mean = tot / n; var = sq / n - mean ** 2
print(f'Round 14: primes 1000 <= p < {N}: {n}.  Number of 1 < a < p with q_p(a) = 0: mean {mean:.3f}, variance {var:.3f} (Poisson would give equal values)')
print('   distribution:', sorted(cnt.items()), '  Poisson(1) expectation for 0,1,2,3,4:', [round(n * math.exp(-1) / math.factorial(k)) for k in range(5)])
# ---- Round 17: Fibonacci analogue.  Primitive part of F_n modulo 4 and 8 for squarefree n.
F = [0, 1]
for i in range(2, 1300): F.append(F[-1] + F[-2])
def primpart(n):
    num = den = 1
    for d in range(1, n + 1):
        if n % d == 0:
            m = mu(n // d)
            if m == 1: num *= F[d]
            elif m == -1: den *= F[d]
    return num // den
res = collections.Counter(); res8 = collections.Counter()
for n in range(13, 1300):
    if mu(n) != 0:
        v = primpart(n)
        if v % 2: res[(n % 6, v % 4)] += 1; res8[v % 8] += 1
        else: res[(n % 6, 'even')] += 1
print('Round 17: primitive part of F_n for squarefree n: counts by (n mod 6, value mod 4):', sorted(res.items(), key=str))
print('   odd values mod 8:', sorted(res8.items()))
# ---- Round 19: explicit form of Theorem 10 (no o(1)): count usable n <= L against 6L/pi^2
def order2(r):
    o, x = 1, 2 % r
    while x != 1: x = x * 2 % r; o += 1
    return o
L = 200000; sqf = bytearray([1]) * (L + 1)
for i in range(2, int(L ** 0.5) + 1):
    for j in range(i * i, L + 1, i * i): sqf[j] = 0
exc = set(); sv = bytearray([1]) * (L + 1)
for i in range(2, int(L ** 0.5) + 1):
    if sv[i]: sv[i * i::i] = bytearray(len(sv[i * i::i]))
for r in range(3, L // 2):
    if sv[r] and r % 4 == 3:
        o = order2(r)
        if r * o <= L and sqf[r * o] and all(r > f for f in range(2, o + 1) if o % f == 0 and sv[f]): exc.add(r * o)
worst = 0.0; run = 0
for n in range(3, L + 1):
    run += sqf[n] and n not in exc
    if n >= 100: worst = max(worst, (6 / math.pi ** 2 * n - run) / math.sqrt(n))
print(f'Round 19: exceptional n up to {L}: {len(exc)}; usable n <= L is at least 6L/pi^2 - {worst:.3f} sqrt(L) for all 100 <= L <= {L}')
