"""Batch 2: order/index of 2, structure of p-1 and p+1, primitive roots, quadratic forms, class numbers."""
import numpy as np, wf, math
d = wf.load(); p = d['p'].astype(np.int64); near, pi = wf.nearmiss(d['p'], d['q2'])
R = lambda *a, **k: wf.run(*a, near=near, pi=pi, **k)
N = len(p); F = wf.feats(); F2 = wf.feats('feat2.u32', 4)
col = lambda M, i: np.array(M[:, i]).astype(np.int64)
# spot checks of the feature files
i = int(np.searchsorted(p, 1093)); assert F[i, 0] == 3 and F[i, 6] ** 2 + F[i, 7] ** 2 == 1093, F[i]
for j in (10, 1000, 10**6, 4 * 10**7):
    pp = int(p[j]); o = (pp - 1) // int(F[j, 0]); assert pow(2, o, pp) == 1
    if pp % 4 == 1: assert int(F[j, 6]) ** 2 + int(F[j, 7]) ** 2 == pp and F[j, 6] % 2 == 1
    if pp % 8 in (1, 3): assert (pp - int(F[j, 8]) ** 2) % 2 == 0 and math.isqrt((pp - int(F[j, 8]) ** 2) // 2) ** 2 * 2 + int(F[j, 8]) ** 2 == pp
    if pp % 3 == 1: assert math.isqrt((pp - int(F[j, 9]) ** 2) // 3) ** 2 * 3 + int(F[j, 9]) ** 2 == pp
    assert pow(int(F2[j, 0]), (pp - 1) // 2, pp) == pp - 1
lp = np.log(p.astype(np.float64))

om1 = col(F, 1); R('H28', 'omega(p-1)', 'Cell = number of distinct prime factors of p-1.', [('w', om1)], cost='needs factoring p-1'); del om1
P1 = col(F, 2); R('H29', 'smoothness of p-1', 'Cell = floor(25*log P+(p-1)/log p), P+ = largest prime factor (extends the ruled-out 13-smooth test to every smoothness level).', [('u', np.minimum((25 * np.log(P1) / lp).astype(np.int64), 24))], cost='needs factoring p-1'); del P1
om2 = col(F, 3); R('H30', 'omega(p+1)', 'Cell = number of distinct prime factors of p+1.', [('w', om2)], cost='needs factoring p+1'); del om2
P2 = col(F, 4); R('H31', 'smoothness of p+1', 'Cell = floor(25*log P+(p+1)/log p).', [('u', np.minimum((25 * np.log(P2) / lp).astype(np.int64), 24))], cost='needs factoring p+1')
c2 = col(F2, 3)
R('H32', '(p+1)/2 prime; 2p-1 prime', 'Cell 1 = (p+1)/2 is prime; cell 1 = 2p-1 is prime (Cunningham chains of the second kind; Sophie Germain/safe already ruled out).', [('halfp1prime=', (2 * P2 == p + 1).astype(np.int64)), ('2p-1prime=', c2)], cost='one extra sieve lookup'); del P2, c2
sq = col(F, 5); R('H33', 'odd square factors of p-1 / p+1', 'Cell 1 = p-1 (resp. p+1) is divisible by the square of an odd prime.', [('p-1:', sq & 1), ('p+1:', sq >> 1)], cost='needs factoring'); del sq

idx = col(F, 0)
R('H34', 'exact index of 2, [F_p^*:<2>]', 'Cell = index (p-1)/ord_p(2) for index <= 100, one pooled cell for larger.', [('i', np.minimum(idx, 101))], cost='needs factoring p-1 + several modexps mod p')
cl = []
for l in (8, 9, 11, 13, 16, 17, 19, 23, 25, 27, 29, 31, 32):
    c = (idx % l == 0).astype(np.int64); c[p % l != 1] = -1; cl.append((f'{l}th-power:', c))
R('H35', '2 is an l-th power residue, l = 8..32', 'Among p = 1 mod l: cell 1 = 2 is an l-th power residue (l = 8,9,11,13,16,17,19,23,25,27,29,31,32; l = 3,4,5,7 already ruled out).', cl, cost='one modexp mod p')
R('H36', 'size of the index of 2', 'Cell = floor(20*log(index)/log p): how short the orbit of 2 is (the exact exclusion ord < 2 log2 p is the extreme end).', [('s', (20 * np.log(idx) / lp).astype(np.int64))], cost='as H34', minexp=20)
ordv = col(F, 11); R('H37', '2-adic valuation of ord_p(2)', 'Cell = v2(ord_p(2)); 0 = odd order.', [('v', ordv)], cost='v2(p-1) squarings mod p'); del ordv
o = (p - 1) // idx
R('H38', 'popcount of ord_p(2)', 'Cell = binary weight of ord_p(2).', [('w', np.bitwise_count(o.astype(np.uint64)).astype(np.int64))], cost='as H34')
R('H39', 'ord_p(2) mod 3, 5, 7, 9, 11', 'Cell = ord_p(2) mod m.', [(f'ord%{m}=', o % m) for m in (3, 5, 7, 9, 11)], cost='as H34'); del o
lpr = col(F2, 0); R('H40', 'least primitive root of p', 'Cell = least primitive root g(p), pooled above 40.', [('g', np.minimum(lpr, 41))], cost='needs factoring p-1'); del lpr
idx3 = col(F2, 1)
R('H41', 'index of 3 and its relation to the index of 2', 'Cells: index of 3 (pooled above 32); idx2 == idx3; gcd(idx2, idx3) pooled above 12.', [('i3=', np.minimum(idx3, 33)), ('same=', (idx == idx3).astype(np.int64)), ('gcd=', np.minimum(np.gcd(idx, idx3), 13))], cost='as H34'); del idx3
pell = col(F2, 2)
R('H42', 'index of the unit 1+sqrt2 (Pell analogue)', 'Cell = N/ord(1+sqrt2) in F_p[sqrt2], N = p-1 or 2(p+1), pooled above 32.', [('i', np.minimum(pell, 33))], cost='needs factoring p+-1'); del pell, idx

a = col(F, 6); b = col(F, 7); m4 = a > 0; sp = np.sqrt(p.astype(np.float64))
neg = np.where(m4, 0, -1)
R('H43', 'p = a^2+b^2: a mod 16, b mod 64', 'p = 1 mod 4, a odd, b even. Cells: a mod 16; b mod 64 (b mod 8 fixes the quartic character of 2, already ruled out; this goes two bits deeper).', [('a%16=', np.where(m4, a % 16, -1)), ('b%64=', np.where(m4, b % 64, -1))], cost='Cornacchia, ~1 modexp mod p')
R('H44', 'p = a^2+b^2: argument of the Gaussian prime', 'Cell = floor(32*a/sqrt p).', [('t', np.where(m4, (32 * a / sp).astype(np.int64), -1))], cost='as H43')
R('H45', 'p = a^2+b^2: a, b mod 3, 5, 7', 'Cells: a mod m and b mod m for m = 3, 5, 7.', [(f'a%{m}=', np.where(m4, a % m, -1)) for m in (3, 5, 7)] + [(f'b%{m}=', np.where(m4, b % m, -1)) for m in (3, 5, 7)], cost='as H43')
mn = np.minimum(a, b)
R('H46', 'p = a^2+b^2 with a small component', 'Cell = min(a,b) for min(a,b) <= 200 (min = 1 is the ruled-out x^2+1 family).', [('min', np.where(m4 & (mn <= 200) & (mn > 1), mn, -1))], cost='as H43', minexp=15)
del a, b, mn
x2 = col(F, 8); m = x2 > 0
R('H47', 'p = x^2+2y^2', 'p = 1,3 mod 8. Cells: x mod 16; floor(32*x/sqrt p).', [('x%16=', np.where(m, x2 % 16, -1)), ('t', np.where(m, (32 * x2 / sp).astype(np.int64), -1))], cost='Cornacchia'); del x2
x3 = col(F, 9); m = x3 > 0
R('H48', 'p = x^2+3y^2', 'p = 1 mod 3. Cells: x mod 16; x mod 9; floor(32*x/sqrt p).', [('x%16=', np.where(m, x3 % 16, -1)), ('x%9=', np.where(m, x3 % 9, -1)), ('t', np.where(m, (32 * x3 / sp).astype(np.int64), -1))], cost='Cornacchia'); del x3

# class numbers h(-p), p = 3 mod 4, p < 4e6
cn = np.loadtxt(wf.D + '/classno.txt', dtype=np.int64)
assert dict(zip(cn[:20, 0].tolist(), cn[:20, 1].tolist()))[163] == 1
j = np.searchsorted(p, cn[:, 0]); ok = (j < N); ok[ok] &= p[j[ok]] == cn[ok, 0]
h = np.full(N, -1, np.int64); h[j[ok]] = cn[ok, 1]; hm = h > 0
ratio = np.where(hm, h / sp, 0)
cl = [(f'h%{mm}=', np.where(hm, h % mm, -1)) for mm in (3, 4, 5, 7)]
rb = np.full(N, -1, np.int64); rb[hm] = wf.qbins(ratio[hm], 10); cl.append(('h/sqrt(p) decile', rb))
R('H49', 'class number h(-p), p = 3 mod 4, p < 4e6', 'Cells: h mod 3, 4, 5, 7; deciles of h/sqrt(p) (i.e. of L(1,chi_p)). Only 141,642 primes: low power.', cl, cost='O(sqrt p) or worse', minexp=20)
