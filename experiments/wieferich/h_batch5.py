"""Batch 5 (second round): hypotheses built on feat3.u32, small.txt (p < 1e6) and cfper.u32 (p < 1e8)."""
import numpy as np, wf, math
d = wf.load(); p = d['p'].astype(np.int64); near, pi = wf.nearmiss(d['p'], d['q2'])
import json, os
DONE = {json.loads(l)['id'] for l in open(wf.RES)}        # lets the script resume after an interruption
R = lambda *a, **k: None if a[0] in DONE else wf.run(*a, near=near, pi=pi, **k)
N = len(p); pf = p.astype(np.float64); G = wf.feats('feat3.u32', 16); F = wf.feats()
col = lambda M, i: np.array(M[:, i]).astype(np.int64)
# ---- spot checks of feat3 against slow Python
def isprime(n):
    if n < 2: return False
    i = 2
    while i * i <= n:
        if n % i == 0: return False
        i += 1
    return True
fib = lambda n, m: pow_fib(n, m)
def pow_fib(n, m):
    a, b = 0, 1
    for bit in bin(n)[2:]:
        c = a * (2 * b - a) % m; e = (a * a + b * b) % m; a, b = (e, (c + e) % m) if bit == '1' else (c, e)
    return a
for j in list(range(0, 300)) + [10**5, 10**6 + 7, 3 * 10**7]:
    pp = int(p[j]); g = [int(v) for v in G[j]]
    assert (g[0] & 1) == isprime(int(bin(pp)[:1:-1], 2)) and ((g[0] >> 1) & 1) == isprime(int(str(pp)[::-1])), pp
    for t, k in enumerate((4, 6, 8, 10, 12)): assert ((g[0] >> (2 + t)) & 1) == isprime(k * pp + 1)
    if pp < 3000:
        for dd, c in ((3, 1), (4, 2), (5, 3)): assert g[c] == sum(1 for x in range(pp) if (x ** dd - x - 1) % pp == 0), (pp, dd, g[c])
        for b, c in ((5, 4), (7, 5), (10, 6)):
            o = 1; x = b % pp
            while x != 1: x = x * b % pp; o += 1
            assert g[c] == (pp - 1) // o
        z = next(n for n in range(1, 2 * pp + 3) if pow_fib(n, pp) == 0); eps = 1 if pp % 5 in (1, 4) else -1; assert g[9] == (pp - eps) // z
        assert g[12] == sum(1 for x in range(1, pp) if (pp - 1) % x == 0) and g[13] == sum(1 for x in range(1, pp + 2) if (pp + 1) % x == 0)
    for e in (3, 7, 20):
        assert ((g[7] >> e) & 1) == isprime(pp + 2 ** e)
        if 2 ** e < pp: assert ((g[8] >> e) & 1) == isprime(pp - 2 ** e)
    n = pp - 1 if pp % 8 in (1, 7) else pp + 1; a, b = 0, 1
    for _ in range(n): a, b = b, (2 * b + a) % (pp * pp) if pp < 3000 else 0
    if pp < 3000: assert a % pp == 0 and a // pp == g[10], pp
    lg = int(wf.feats('feat2.u32', 4)[j, 0]); assert (pow(lg, pp - 1, pp * pp) - 1) // pp == g[11]
print('feat3 checks passed', flush=True)

fl = col(G, 0)
R('H66', 'reversal of p is prime (binary, decimal)', 'Cell 1 = the bit-reversal of p is prime; cell 1 = the decimal reversal of p is prime (emirps and palindromic primes).', [('binrev=', fl & 1), ('decrev=', (fl >> 1) & 1)], cost='one primality test')
R('H83', 'k*p + 1 prime for k = 4, 6, 8, 10, 12', 'Cell 1 = k*p+1 is prime (generalised Sophie Germain; k = 2 was already ruled out).', [(f'{k}p+1=', (fl >> (2 + t)) & 1) for t, k in enumerate((4, 6, 8, 10, 12))], cost='one primality test'); del fl
R('H70', 'splitting of x^3 - x - 1 mod p', 'Cell = number of roots mod p (0, 1, 3): Frobenius class in the S3 field of discriminant -23, i.e. whether p is represented by x^2+xy+6y^2. A non-abelian condition, not a residue class.', [('roots=', col(G, 1))], cost='~1 modexp in F_p[x]/(f)')
R('H71', 'splitting of x^4 - x - 1 and x^5 - x - 1 mod p', 'Cell = number of roots mod p (S4 and S5 Chebotarev classes).', [('quartic roots=', col(G, 2)), ('quintic roots=', col(G, 3))], cost='~1 modexp in F_p[x]/(f)')
R('H76', 'index of 5, 7 and 10', 'Cells: [F_p^*:<5>], [F_p^*:<7>], [F_p^*:<10>] (the last is (p-1)/decimal period of 1/p), each pooled above 32.', [('i5=', np.minimum(col(G, 4), 33)), ('i7=', np.minimum(col(G, 5), 33)), ('i10=', np.minimum(col(G, 6), 33))], cost='needs factoring p-1')
mp = col(G, 7); mn = col(G, 8)
cells = []
for k in (range(3, 21) if 'H82' not in DONE else []):                      # one sub-test at a time: holding all 37 category arrays needs > 15 GB
    for sg, mk in (('+', mp), ('-', mn)): cells += [(f'p{sg}2^{k}:{c}', n, o, e, z) for c, n, o, e, z in wf.cell_stats((mk >> k) & 1, near, pi)]
cnt = np.bitwise_count(mp.astype(np.uint64)).astype(np.int64) + np.bitwise_count(mn.astype(np.uint64)).astype(np.int64)
cells += [(f'count{c}', n, o, e, z) for c, n, o, e, z in wf.cell_stats(cnt, near, pi)]; del cnt
'H82' in DONE or wf.record('H82', 'p +- 2^k prime, k = 3..20', 'Cell 1 = p+2^k (resp. p-2^k) is prime; and the number of such k. Binary-adapted neighbours (twins and cousins were already covered).', cells, cost='primality tests'); del mp, mn
R('H84', 'Fibonacci entry point index', 'Cell = (p - (5/p))/z(p) where z(p) is the first n with p | F_n (index of the golden ratio), pooled above 32.', [('i', np.minimum(col(G, 9), 33))], cost='needs factoring p+-1')
lpr = col(wf.feats('feat2.u32', 4), 0)
for hid, c, nm, ds, msk in (('H87', 10, 'Pell quotient', 'P_{p-(2/p)}/p mod p for the Pell numbers (Wall-Sun-Sun analogue for 1+sqrt2)', None),
                            ('H88', 11, 'Fermat quotient to the base of the least primitive root g (g != 2)', 'q_g(p) with g the least primitive root, restricted to primes with g != 2 (for g = 2 it is q_2 itself, a trivial identity)', lpr != 2)):
    v = np.array(G[:, c]); nv, _ = wf.nearmiss(d['p'], v)
    c1 = np.minimum((v / pf * 50).astype(np.int64), 49); c2 = nv.astype(np.int64)
    if msk is not None: c1[~msk] = -1; c2[~msk] = -1
    R(hid, nm, f'{ds}. Cells: floor(50*value/p); near miss yes/no.', [('bin', c1), ('near=', c2)], cost='one more exponentiation (not a saving)'); del v, nv, c1, c2
del lpr
R('H89', 'number of divisors of p-1 and of p+1', 'Cell = d(p-1); cell = d(p+1) (values with enough primes).', [('d(p-1)=', np.minimum(col(G, 12), 600)), ('d(p+1)=', np.minimum(col(G, 13), 600))], cost='needs factoring')
R('H90', 'second largest prime factor of p-1', 'Cell = floor(25*log P2/log p), P2 = second largest distinct prime factor of p-1 (0 if none).', [('u', (25 * np.log(np.maximum(col(G, 14), 1)) / np.log(pf)).astype(np.int64))], cost='needs factoring p-1')
oo = col(G, 15)
R('H97', 'omega(ord_p(2)); ord_p(2) prime', 'Cells: number of distinct prime factors of ord_p(2); ord_p(2) prime yes/no (p is then a divisor of a Mersenne number with prime exponent).', [('w', oo & 255), ('ordprime=', oo >> 8)], cost='needs ord_p(2)'); del oo

# cubic Jacobi sum 4p = L^2 + 27 M^2
x = col(F, 9); m3 = x > 0; y = np.zeros(N, np.int64); y[m3] = np.round(np.sqrt((p[m3] - x[m3] ** 2) / 3)).astype(np.int64); assert (x[m3] ** 2 + 3 * y[m3] ** 2 == p[m3]).all()
A = 2 * x; B = 2 * y
for a2, b2 in ((x + 3 * y, np.abs(x - y)), (np.abs(x - 3 * y), x + y)):
    use = (B % 3 != 0) & (b2 % 3 == 0); A = np.where(use, a2, A); B = np.where(use, b2, B)
assert (B[m3] % 3 == 0).all(); Lc = A; Mc = B // 3; assert (Lc[m3] ** 2 + 27 * Mc[m3] ** 2 == 4 * p[m3]).all()
R('H80', 'cubic Jacobi sum: 4p = L^2 + 27M^2', 'p = 1 mod 3. Cells: L mod 5, 7, 8; M mod 4, 5, 7 (L, M both even is the ruled-out cubic character of 2).', [(f'L%{m}=', np.where(m3, Lc % m, -1)) for m in (5, 7, 8)] + [(f'M%{m}=', np.where(m3, Mc % m, -1)) for m in (4, 5, 7)], cost='Cornacchia')
del x, y, A, B, Lc, Mc
a = col(F, 6); b = col(F, 7); x2 = col(F, 8); m8 = (p & 7) == 1
y2 = np.zeros(N, np.int64); y2[m8] = np.round(np.sqrt((p[m8] - x2[m8] ** 2) / 2)).astype(np.int64); assert (x2[m8] ** 2 + 2 * y2[m8] ** 2 == p[m8]).all()
R('H81', 'joint a^2+b^2 and x^2+2y^2 data (octic level)', 'p = 1 mod 8, p = a^2+b^2 = x^2+2y^2. Cell = (b/4 mod 8, y/2 mod 4): the combination that governs 8th and 16th power characters of 2.', [('c', np.where(m8, (b // 4 % 8) * 4 + (y2 // 2 % 4), -1))], cost='two Cornacchia runs'); del a, b, x2, y2

# p < 1e6 : O(p) invariants
S = np.loadtxt(wf.D + '/small.txt', dtype=np.int64); M = len(S); assert (S[:, 0] == p[:M]).all()
def emb(v):
    c = np.full(N, -1, np.int64); c[:M] = v; return c
ap = S[:, 1]; sp_ = np.sqrt(S[:, 0].astype(float))
R('H72', 'Frobenius trace a_p of the elliptic curve 11a (p < 1e6)', 'Non-CM curve y^2+y = x^3-x^2. Cells: a_p mod 2, 3, 5; sign of a_p; 10 bins of a_p/(2 sqrt p) (Sato-Tate angle). Only 78,494 primes: low power.',
  [('ap%2=', emb(ap % 2)), ('ap%3=', emb(ap % 3)), ('ap%5=', emb(ap % 5)), ('sign', emb(np.sign(ap) + 1)), ('ST', emb(np.minimum(((ap / (2 * sp_) + 1) * 5).astype(np.int64), 9)))], cost='O(p) here (Schoof in general)', minexp=20)
for hid, c, nm, ds in (('H77', 2, 'Wilson quotient (p < 1e6)', 'w(p) = ((p-1)!+1)/p mod p'), ('H78', 3, 'Bernoulli number B_{p-3} via sum k^-3 (p < 1e6)', 'sum_{k<=(p-1)/2} k^-3 mod p, a fixed multiple of B_{p-3} (Wolstenholme-type quantity)'), ('H79', 4, 'Euler number E_{p-3} via sum k^-2 (p < 1e6)', 'sum_{k<p/4} k^-2 mod p, a fixed multiple of E_{p-3}')):
    v = S[:, c]; nv, _ = wf.nearmiss(S[:, 0], v)
    R(hid, nm, f'{ds}. Cells: floor(20*value/p); near miss of that quantity yes/no. Low power (78,494 primes).', [('bin', emb(v * 20 // S[:, 0])), ('near=', emb(nv.astype(np.int64)))], cost='O(p)', minexp=20)
gf = S[:, 5]; c = np.where(S[:, 0] % 4 == 3, (gf == 1).astype(np.int64), -1)
R('H100', 'sign of ((p-1)/2)! mod p (p = 3 mod 4, p < 1e6)', 'Cell 1 = ((p-1)/2)! = +1 mod p, cell 0 = -1 (Mordell: decided by the class number h(-p) mod 4). Low power.', [('plus=', emb(c))], cost='O(p) / class number', minexp=20)
# CF period of sqrt p, p < 1e8
P = np.fromfile(wf.D + '/cfper.u32', dtype=np.uint32).astype(np.int64); M = len(P)
rb = np.full(N, -1, np.int64); rb[:M] = wf.qbins(P / np.sqrt(pf[:M]), 20)
R('H85', 'period of the continued fraction of sqrt(p) (p < 1e8)', 'Cells: 20 quantile bins of period/sqrt(p) (a proxy for the regulator of Q(sqrt p)); period mod 3; period mod 5.', [('q', rb), ('per%3=', emb(P % 3)), ('per%5=', emb(P % 5))], cost='O(sqrt p)')
