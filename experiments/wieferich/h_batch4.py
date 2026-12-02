"""Batch 4 (second round): further hypotheses needing only p, neighbouring primes, or cheap modular chains."""
import numpy as np, wf, math
d = wf.load(); p = d['p'].astype(np.int64); near, pi = wf.nearmiss(d['p'], d['q2'])
R = lambda *a, **k: wf.run(*a, near=near, pi=pi, **k)
N = len(p); pf = p.astype(np.float64)
pc = lambda x: np.bitwise_count(x.astype(np.uint64)).astype(np.int64)
def digits(x, b):
    out = []; x = x.copy()
    while x.any(): out.append(x % b); x //= b
    return out
def vpow(b, e, m):
    """elementwise b^e mod m for int64 arrays, m < 2^31"""
    r = np.ones(len(m), np.int64); b = b % m; e = e.copy()
    while e.any():
        o = (e & 1) == 1; r[o] = r[o] * b[o] % m[o]; b = b * b % m; e >>= 1
    return r
def chi_z(cats, minexp=20):
    cs = wf.cell_stats(cats, near, pi, minexp=minexp); chi = sum(t[4] ** 2 for t in cs); df = len(cs)
    return df, sum(t[1] for t in cs), sum(t[2] for t in cs), sum(t[3] for t in cs), ((chi / df) ** (1 / 3) - (1 - 2 / (9 * df))) / math.sqrt(2 / (9 * df))

R('H62', 'alternating binary digit sum of p', 'Cell = (ones in even positions) - (ones in odd positions) + 16 (only its residue mod 3 is a residue-class property).', [('d', pc(p & 0x55555555) - pc(p & 0x2AAAAAAA) + 16)], cost='O(1)')
c11 = pc(p & (p >> 1))
R('H63', 'adjacent 11 pairs in binary p; Rudin-Shapiro sign', 'Cells: number of positions with two consecutive 1 bits; its parity (Rudin-Shapiro sequence).', [('n11=', c11), ('RS=', c11 & 1)], cost='O(1)'); del c11
R('H64', 'base-6 and base-12 digit sums of p', 'Cells: digit sum in base 6; digit sum in base 12.', [('b6s', sum(digits(p, 6))), ('b12s', sum(digits(p, 12)))], cost='O(log p)')
def ndistinct(b):
    m = np.zeros(N, np.int64)
    for dg in digits(p, b): m |= (np.int64(1) << dg)
    return pc(m)
R('H65', 'number of distinct digits of p (hex, decimal)', 'Cells: how many different hexadecimal digits occur in p; how many different decimal digits.', [('hex', ndistinct(16)), ('dec', ndistinct(10))], cost='O(log p)')
s = np.floor(np.sqrt(pf)).astype(np.int64); s -= (s * s > p)
R('H67', 'p mod floor(sqrt p)', 'Cell = floor(50*(p mod s)/s), s = floor(sqrt p): a modulus that moves with p.', [('bin', (p % s) * 50 // s)], cost='O(1)'); del s
cells = []
for k in range(10, 15):
    for sg in (-1, 1):
        m = (1 << k) + sg; df, n_, o_, e_, z = chi_z(p % m); cells.append((f'mod 2^{k}{"+" if sg > 0 else "-"}1 ({df} classes)', n_, o_, e_, z))
wf.record('H68', 'residue classes mod 2^k - 1 and 2^k + 1, k = 10..14', 'One chi-square per modulus as a z-score. These are the moduli natural to base 2 (binary digit-block sums).', cells, cost='O(1)', note='z is a heterogeneity statistic, not a signed deficit')
l10 = np.log10(pf); l3 = np.log(pf) / math.log(3)
R('H69', 'position of p inside its decade / power of 3', 'Cells: floor(50*frac(log10 p)); floor(50*frac(log3 p)).', [('dec', ((l10 - np.floor(l10)) * 50).astype(np.int64)), ('ter', ((l3 - np.floor(l3)) * 50).astype(np.int64))], cost='O(1)'); del l10, l3

g = np.array(wf.feats('feat2.u32', 4)[:, 0]).astype(np.int64)        # least primitive root
r2 = vpow(np.full(N, 2, np.int64), (p + 1) // 4, p); m7 = (p & 7) == 7; assert (r2[m7] * r2[m7] % p[m7] == 2).all()
R('H73', 'square root of 2 mod p', 'p = 7 mod 8. Cell = floor(50*r/p) with r = 2^((p+1)/4) mod p, the root that is itself a square.', [('bin', np.where(m7, r2 * 50 // p, -1))], cost='one modexp mod p'); del r2
m4 = (p & 3) == 1; i_ = vpow(g, (p - 1) // 4, p); assert (i_[m4] * i_[m4] % p[m4] == p[m4] - 1).all(); i_ = np.minimum(i_, p - i_)
R('H74', 'square root of -1 mod p', 'p = 1 mod 4. Cell = floor(50*i/(p/2)) with i the smaller root of x^2 = -1.', [('bin', np.where(m4, i_ * 100 // p, -1))], cost='one modexp mod p'); del i_
m3 = (p % 3) == 1; w = vpow(g, (p - 1) // 3, p); assert ((w[m3] * w[m3] + w[m3] + 1) % p[m3] == 0).all(); w = np.minimum(w, p - 1 - w)
R('H75', 'primitive cube root of unity mod p', 'p = 1 mod 3. Cell = floor(50*w/(p/2)) with w the smaller root of x^2+x+1.', [('bin', np.where(m3, w * 100 // p, -1))], cost='one modexp mod p'); del w, g

a = np.ones(N, np.int64); b = np.zeros(N, np.int64); x = p.copy()
while x.any():
    o = (x & 1) == 1; act = x > 0
    b = np.where(act & o, a + b, b); a = np.where(act & ~o, a + b, a); x >>= 1
R('H86', "Stern diatomic value s(p)", 'Number of hyperbinary representations of p-1. Cells: s(p) mod 2, mod 3, mod 5; 20 quantile bins of s(p).', [('s%2=', b % 2), ('s%3=', b % 3), ('s%5=', b % 5), ('q', wf.qbins(b.astype(np.float64), 20))], cost='O(log p)'); del a, b, x

x = (np.int64(1) << 32) % p; cl = []
for k in range(6, 11):
    x = x * x % p
    if k in (6, 8, 10): cl.append((f'2^(2^{k}):', x * 50 // p))
R('H91', 'partial chain 2^(2^k) mod p, k = 6, 8, 10', 'A truncated version of the test itself: cell = floor(50*(2^(2^k) mod p)/p). Would be a cheaper pre-test.', cl, cost='k squarings mod p')
x = p.astype(np.uint64); inv = x.copy()
for _ in range(5): inv = (inv * (np.uint64(2) - x * inv)) & np.uint64(0xFFFFFFFF)
rinv = vpow((p + 1) // 2, np.full(N, 32, np.int64), p)
R('H92', 'Montgomery constants of p', 'Cells: top 6 bits of p^-1 mod 2^32 taken jointly (64 cells); floor(50*(2^-32 mod p)/p).', [('ninv_top6=', (inv >> np.uint64(26)).astype(np.int64)), ('Rinv', rinv * 50 // p)], cost='already computed by the baseline'); del x, inv, rinv

gd = np.diff(p); gn = np.append(gd, -2); gp = np.insert(gd, 0, -2); del gd; ok = (gn > 0) & (gp > 0)
R('H93', 'second difference of consecutive primes', 'Cell = (next gap - previous gap)/2 clipped to [-20, 20].', [('d', np.where(ok, np.clip((gn - gp) // 2, -20, 20) + 20, -1))], cost='free (sieve)')
R('H94', 'joint (previous gap, next gap) constellations', 'Cell = (previous gap, next gap) for both gaps <= 12: triplets, quadruplet members and similar patterns.', [('pat', np.where(ok & (gn <= 12) & (gp <= 12), (gp // 2) * 10 + gn // 2, -1))], cost='free (sieve)', minexp=20)
del gn, gp, ok
dens = np.searchsorted(p, p + 500) - np.searchsorted(p, p - 500)
R('H95', 'local prime density', 'Cell = number of primes in (p-500, p+500).', [('n', dens)], cost='free (sieve)'); del dens
cl = []
for D in (3, 7, 11, 19, 43, 67, 163):
    t = 4 * p - D; r = np.floor(np.sqrt(t.astype(np.float64))).astype(np.int64); cl.append((f'n^2+n+{(D + 1) // 4}:', np.where((r * r == t) | ((r + 1) ** 2 == t), 1, -1)))
R('H96', 'values of the class-number-one polynomials n^2+n+A', 'p = n^2+n+A for A = 1, 2, 3, 5, 11, 17, 41 (4p - D a square, D = 3..163), including the Euler polynomial.', cl, cost='O(1)', minexp=15)

L = np.floor(np.log2(pf)).astype(np.int64) + 1; A = np.int64(1) << L; B = p.copy(); ln = np.zeros(N, np.int64); mx = np.zeros(N, np.int64)
while True:
    m = B > 0
    if not m.any(): break
    q = np.zeros(N, np.int64); q[m] = A[m] // B[m]; mx = np.maximum(mx, q); ln += m; A, B = B, np.where(m, A - q * np.where(m, B, 1), 0)
R('H98', 'continued fraction of p/2^L', 'L = bit length of p. Cells: length of the continued fraction of p/2^L; largest partial quotient (capped at 60).', [('len', ln), ('maxpq', np.minimum(mx, 60))], cost='O(log p)'); del A, B, ln, mx, L
x = np.full(N, 4, np.int64); cl = []
for k in range(1, 13):
    x = (x * x - 2) % p
    if k in (6, 12): cl.append((f's_{k}:', x * 50 // p))
R('H99', 'partial Lucas-Lehmer chain s_k mod p', 's_0 = 4, s_{k+1} = s_k^2 - 2 (powers of 2+sqrt3). Cell = floor(50*s_k/p) for k = 6, 12.', cl, cost='k squarings mod p'); del x
cl = []
for k, fac in ((11, (23, 89)), (23, (47, 178481)), (29, (233, 1103, 2089)), (37, (223, 616318177))):
    js = np.ones(N, np.int64)
    for l in fac:
        lv = np.full(N, l, np.int64); e = vpow(p % l, np.full(N, (l - 1) // 2, np.int64), lv); js *= np.where(e == 1, 1, -1)
    cl.append((f'(p|2^{k}-1)=', (js + 1) // 2))
R('H101', 'Jacobi symbol of p modulo composite Mersenne numbers', 'Cell = Jacobi symbol (p | 2^k - 1) for k = 11, 23, 29, 37 (prime factors up to 6e8, far beyond the residue range already examined).', cl, cost='O(log p)')
