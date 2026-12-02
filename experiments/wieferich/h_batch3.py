"""Batch 3: other bases, p-adic digits, continued fractions, harmonic sums, multi-modulus combinations."""
import numpy as np, wf, math
from fractions import Fraction
d = wf.load(); p = d['p'].astype(np.int64); near, pi = wf.nearmiss(d['p'], d['q2'])
R = lambda *a, **k: wf.run(*a, near=near, pi=pi, **k)
N = len(p); pf = p.astype(np.float64)
nb = {}
for g in (3, 5, 7):
    ng, _ = wf.nearmiss(d['p'], d[f'q{g}']); nb[g] = ng
    cb = np.minimum((d[f'q{g}'] / pf * 50).astype(np.int64), 49)
    R({3: 'H50', 5: 'H51', 7: 'H52'}[g], f'base-{g} Fermat quotient (binned, non-linear)',
      f'Cells: floor(50*q_{g}(p)/p); and base-{g} near miss yes/no.' + (' (Linear correlation with base 3 was ruled out; this checks any non-linear dependence.)' if g == 3 else ''),
      [('bin', cb), (f'near{g}=', ng.astype(np.int64))], cost='one more exponentiation (not a saving)')
fq = np.array(wf.feats()[:, 10]); nf, _ = wf.nearmiss(d['p'], fq)
R('H53', 'Fibonacci (Wall-Sun-Sun) quotient', 'Cells: floor(50*(F_{p-(5/p)}/p mod p)/p); Fibonacci near miss yes/no.', [('bin', np.minimum((fq / pf * 50).astype(np.int64), 49)), ('nearF=', nf.astype(np.int64))], cost='one Lucas chain mod p^2 (not a saving)')
R('H54', 'number of other bases with a near miss', 'Cell = how many of bases 3, 5, 7, Fibonacci are near misses at p (0..4).', [('k', nb[3].astype(np.int64) + nb[5] + nb[7] + nf)], cost='not a saving', minexp=5)
del fq, nf, nb

# H55 second p-adic digit: 2^(p-1) = 1 + q0 p + q1 p^2 (mod p^3), p < 5e7
M = int(np.searchsorted(p, 5 * 10**7)); pl = p[:M].tolist(); q1 = np.empty(M, np.int64)
for i, pp in enumerate(pl):
    t = (pow(2, pp - 1, pp ** 3) - 1) // pp; q1[i] = t // pp
    if i < 1000: assert t % pp == d['q2'][i]
c = np.full(N, -1, np.int64); c[:M] = np.minimum(q1 * 50 // p[:M], 49)
c2 = np.full(N, -1, np.int64); n1, _ = wf.nearmiss(p[:M], q1); c2[:M] = n1
R('H55', 'second p-adic digit of 2^(p-1)', 'p < 5e7. 2^(p-1) = 1 + q0 p + q1 p^2 mod p^3. Cells: floor(50*q1/p); q1 near miss yes/no.', [('bin', c), ('near_q1=', c2)], cost='more expensive than the test')

# H56 truncated harmonic sums (q_2 = -H_{(p-1)/2}/2 mod p; test whether a cheap partial sum carries signal), p < 1e8
M = int(np.searchsorted(p, 10**8)); pl = p[:M].tolist(); cl = []
for K in (16, 64, 256):
    H = sum(Fraction(1, k) for k in range(1, K + 1)); nu, de = H.numerator, H.denominator
    c = np.full(N, -1, np.int64)
    c[:M] = [((nu % pp) * pow(de % pp, -1, pp) % pp) * 50 // pp if de % pp else -1 for pp in pl]
    cl.append((f'H_{K}bin', c))
R('H56', 'truncated harmonic sum H_K mod p, K = 16, 64, 256', 'p < 1e8. Since H_{(p-1)/2} = -2 q_2(p) mod p, test whether the first K terms already carry information: cell = floor(50*(H_K mod p)/p).', cl, cost='O(K) mulmods')

# H57 low-height multiples: min over e of |2^e mods p| / p for e = L..L+20, L = bit length of p
L = np.floor(np.log2(pf)).astype(np.int64) + 1
r = (np.int64(1) << L) - p; best = np.minimum(r, p - r)
for _ in range(20):
    r = 2 * r; r -= np.where(r >= p, p, 0); best = np.minimum(best, np.minimum(r, p - r))
R('H57', 'near-divisors of 2^e - c with e just above log2 p', 'Feature = min_{L<=e<=L+20} |2^e mod p|/p (centred), L = bit length. Small values = p almost divides 2^e -+ c; the exact exclusion ord < 2 log2 p is the c = 1 end. Cells: 40 equal-population bins plus the lowest 0.1% tail.',
  [('q', wf.qbins(best / pf, 40)), ('tail', (best / pf < np.quantile(best / pf, 0.001)).astype(np.int64))], cost='O(1)')
del r, best, L

# H58 fine structure of q itself and its continued fraction (not a filter; a structural check), against shuffled surrogates
rng = np.random.default_rng(12345)
def cf_stats(q, pp):
    a = pp.copy(); b = np.minimum(q, pp - q).astype(np.int64); ln = np.zeros(len(pp), np.int64); a2 = np.zeros(len(pp), np.int64); mx = np.zeros(len(pp), np.int64); step = 0
    while True:
        m = b > 0
        if not m.any(): break
        quo = np.zeros(len(pp), np.int64); quo[m] = a[m] // b[m]
        if step == 1: a2 = quo.copy()
        if step >= 1: mx = np.maximum(mx, quo)
        ln += m; a, b = b, np.where(m, a - quo * np.where(m, b, 1), 0); step += 1
    return ln, a2, mx
cells = []
S = slice(N - 20_000_000, N)                       # last 20M primes
ps = p[S]; qs = d['q2'][S].astype(np.int64); sur = (rng.random(len(ps)) * ps).astype(np.int64)
lo, a2o, mxo = cf_stats(qs, ps); ls, a2s, mxs = cf_stats(sur, ps)
def zmean(x, y): return (x.mean() - y.mean()) / math.sqrt(x.var() / len(x) + y.var() / len(y))
cells.append(('CF length mean', len(ps), 0, 0.0, zmean(lo.astype(float), ls.astype(float))))
cells.append(('log max partial quotient mean', len(ps), 0, 0.0, zmean(np.log(mxo + 1.0), np.log(mxs + 1.0))))
nm = near[S]; nsur = (np.minimum(sur, ps - sur) * 100 < ps)
for v in (1, 2, 3, 4):
    x = (a2o[nm] == v); y = (a2s[nsur] == v); pr = (x.sum() + y.sum()) / (len(x) + len(y))
    cells.append((f'a2={v} | near miss', int(len(x)), int(x.sum()), float(pr * len(x)), (x.mean() - y.mean()) / math.sqrt(pr * (1 - pr) * (1 / len(x) + 1 / len(y)))))
q = d['q2'].astype(np.int64)
for mod in (2, 3, 16):
    cnt = np.bincount(q % mod, minlength=mod); e = N / mod
    for k in range(mod): cells.append((f'q%{mod}={k}', N, int(cnt[k]), e, (cnt[k] - e) / math.sqrt(e * (1 - 1 / mod))))
wf.record('H58', 'continued fraction and low digits of q(p)/p', 'Structure of q itself versus uniform surrogates (last 20M primes for the CF part): CF length, largest partial quotient, second partial quotient given a near miss; q mod 2, 3, 16. A deviation would not be a filter but would break the random model.', cells, cost='needs q (not a filter)', note='two-sample / multinomial z-scores, not near-miss cells')

# H59 multi-modulus combinations (interactions invisible to single moduli <= 512)
sm = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97]
phi1 = np.ones(N); phi2 = np.ones(N); nqr = np.zeros(N, np.int64); lnr = np.zeros(N, np.int64)
for l in sm:
    phi1 *= np.where(p % l == 1, 1 - 1 / l, 1.0); phi2 *= np.where(p % l == l - 1, 1 - 1 / l, 1.0)
    isqr = np.zeros(l, bool); isqr[[x * x % l for x in range(1, l)]] = True
    r = isqr[p % l]; nqr += r                                   # p is a QR mod l
    lnr = np.where((lnr == 0) & ~r, l, lnr)
R('H59', 'combinations over many small moduli', 'Cells: 20 quantile bins of prod_{l<=97, l|p-1}(1-1/l) (proxy for phi(p-1)/(p-1)); same for p+1; number of l <= 97 with p a QR mod l; least l with p a non-residue mod l.',
  [('phi(p-1)', wf.qbins(phi1, 20)), ('phi(p+1)', wf.qbins(phi2, 20)), ('nQR', nqr), ('leastNR', lnr)], cost='O(1) with sieve data')
del phi1, phi2, nqr, lnr
cells = []
for mname, mm in (('30030', 30030), ('2^16', 65536), ('3^8', 6561), ('5^5', 3125), ('7^4', 2401), ('510510/17', 30030 * 1), ('9699690>>', 0)):
    if mm == 0 or mname == '510510/17': continue
    cs = wf.cell_stats(p % mm, near, pi, minexp=20); chi = sum(t[4] ** 2 for t in cs); df = len(cs)
    cells.append((f'mod {mname} ({df} classes)', sum(t[1] for t in cs), sum(t[2] for t in cs), sum(t[3] for t in cs), ((chi / df) ** (1 / 3) - (1 - 2 / (9 * df))) / math.sqrt(2 / (9 * df))))
wf.record('H60', 'joint residue classes mod 30030, 2^16, 3^8, 5^5, 7^4', 'One chi-square over all residue classes per modulus, as a z-score (Wilson-Hilferty). Tests interactions between the small moduli and joint low bits, beyond single moduli <= 512 and single bits.', cells, cost='O(1)', note='z is a heterogeneity statistic, not a signed deficit')

# H61 Collatz total stopping time (p < 1e8)
M = int(np.searchsorted(p, 10**8)); x = p[:M].copy(); st = np.zeros(M, np.int64); act = x > 1
while act.any():
    xa = x[act]; x[act] = np.where(xa & 1, 3 * xa + 1, xa >> 1); st += act; act = x > 1
c = np.full(N, -1, np.int64); c[:M] = np.minimum(st // 8, 60)
R('H61', 'Collatz total stopping time of p', 'p < 1e8. Cell = floor(stopping time / 8).', [('t', c)], cost='O(100) ops')
