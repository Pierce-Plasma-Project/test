"""How many Wieferich primes should there be?  Test the counting model on all stored quotients (11 <= p < 1e10).
Model: q(p) is uniform on {0..p-1}, independently for each prime.  Then
  #{p in range : |q(p)| <= A}  is Poisson-like with mean  sum_p min(1, (2A+1)/p),
and the number of Wieferich primes (A = 0) in (a, b] has mean sum 1/p ~ ln(ln b / ln a)."""
import numpy as np, wf, math, json
A_LIST = [0, 1, 10, 100, 1000, 10**4, 10**5]
decades = [(10**k, 10**(k + 1)) for k in range(1, 10)]
S = {dc: 0.0 for dc in decades}; cnt = {dc: {A: 0 for A in A_LIST} for dc in decades}; ex = {dc: {A: 0.0 for A in A_LIST} for dc in decades}; var = {dc: {A: 0.0 for A in A_LIST} for dc in decades}
hist = np.zeros(1000, np.int64); closest = []
def feed(p, q, do_hist):
    p = p.astype(np.int64); q = q.astype(np.int64); c = np.minimum(q, p - q)          # |q| with q centred
    for lo, hi in decades:
        m = (p >= lo) & (p < hi)
        if not m.any(): continue
        pm = p[m]; cm = c[m]; S[(lo, hi)] += float((1.0 / pm).sum())
        for A in A_LIST:
            pr = np.minimum(1.0, (2 * A + 1) / pm); cnt[(lo, hi)][A] += int((cm <= A).sum()); ex[(lo, hi)][A] += float(pr.sum()); var[(lo, hi)][A] += float((pr * (1 - pr)).sum())
    if do_hist: hist[:] += np.bincount(np.minimum((q.astype(np.float64) / p * 1000).astype(np.int64), 999), minlength=1000)
    j = np.nonzero(c <= 50)[0]; closest.extend(zip(p[j].tolist(), np.where(q[j] <= p[j] - q[j], q[j], q[j] - p[j]).tolist()))
d = wf.load(); feed(d['p'], d['q2'], False); del d
R = np.memmap(wf.D + '/heldout.u64', dtype=np.uint64, mode='r').reshape(-1, 2); CH = 20_000_000
for s in range(0, len(R), CH):
    blk = np.array(R[s:s + CH]); feed(blk[:, 0], blk[:, 1], True)
out = {'decades': [], 'totals': {}}
print('Sum of 1/p per decade versus ln(ln b / ln a):')
for lo, hi in decades:
    print(f'  [{lo:.0e},{hi:.0e})  sum 1/p = {S[(lo, hi)]:.6f}   ln(ln b/ln a) = {math.log(math.log(hi) / math.log(max(lo, 11))):.6f}   Wieferich found: {cnt[(lo, hi)][0]}')
    out['decades'].append(dict(lo=lo, hi=hi, sum_inv_p=S[(lo, hi)], wieferich=cnt[(lo, hi)][0]))
print('\nCounts of primes with |q(p)| <= A, 11 <= p < 1e10 (455,052,507 primes):')
for A in A_LIST:
    o = sum(cnt[dc][A] for dc in decades); e = sum(ex[dc][A] for dc in decades); v = sum(var[dc][A] for dc in decades)
    o2 = sum(cnt[dc][A] for dc in decades[2:]); e2 = sum(ex[dc][A] for dc in decades[2:]); v2 = sum(var[dc][A] for dc in decades[2:])
    print(f'  A = {A:6d}: observed {o:8d}  expected {e:11.2f}  z = {(o - e) / math.sqrt(v):+.2f}     (p >= 1000 only: {o2} vs {e2:.2f}, z = {(o2 - e2) / math.sqrt(v2):+.2f})')
    out['totals'][A] = dict(obs=o, exp=e, z=(o - e) / math.sqrt(v))
n = hist.sum(); chi = float(((hist - n / 1000) ** 2 / (n / 1000)).sum()); zc = ((chi / 999) ** (1 / 3) - (1 - 2 / (9 * 999))) / math.sqrt(2 / (9 * 999))
print(f'\nUniformity of q/p on the held-out range, 1000 bins, {n} primes: chi2 = {chi:.1f} on 999 df, z = {zc:+.2f}')
out['uniformity'] = dict(chi2=chi, df=999, z=zc)
closest.sort(key=lambda t: (abs(t[1]), t[0])); print('\nClosest misses below 1e10 (p, q):', [t for t in closest if abs(t[1]) <= 3])
out['closest'] = [t for t in closest if abs(t[1]) <= 10]
json.dump(out, open('count_model.json', 'w'), indent=1)
print('\nModel predictions (mean = ln(ln b/ln a); P(none) = ln a / ln b):')
for a, b, nm in ((11, 1e10, '11 .. 1e10 (this work)'), (11, 2**64, '11 .. 2^64'), (2**64, 2**65, '2^64 .. 2^65'), (2**64, 2**70, '2^64 .. 2^70'), (2**64, 2**80, '2^64 .. 2^80'), (2**64, 2**128, '2^64 .. 2^128'), (2**64, 2**640, '2^64 .. 2^640')):
    mu = math.log(math.log(b) / math.log(a)); print(f'  {nm:24s} expected {mu:.4f}   P(at least one) = {1 - math.exp(-mu):.4f}')
