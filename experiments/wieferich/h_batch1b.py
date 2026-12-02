"""Batch 1b: neighbourhood of p in the sequence of primes."""
import numpy as np, wf
d = wf.load(); p = d['p'].astype(np.int64); near, pi = wf.nearmiss(d['p'], d['q2'])
R = lambda *a, **k: wf.run(*a, near=near, pi=pi, **k)
N = len(p)
g = np.diff(p); gn = np.append(g, -2); gp = np.insert(g, 0, -2); del g
R('H22', 'gap to the next prime', 'Cell = (next prime - p)/2, capped at 60.', [('g', np.where(gn > 0, np.minimum(gn // 2, 60), -1))], cost='free (sieve)')
R('H23', 'gap to the previous prime', 'Cell = (p - previous prime)/2, capped at 60.', [('g', np.where(gp > 0, np.minimum(gp // 2, 60), -1))], cost='free (sieve)')
iso = np.where((gn > 0) & (gp > 0), (np.minimum(gn, gp) >= 60).astype(np.int64) + 2 * (np.maximum(gn, gp) <= 6), -1)
R('H24', 'isolated primes / primes in tight clusters', 'Cell 1 = both neighbouring gaps >= 60; cell 2 = both gaps <= 6; cell 0 = neither.', [('c', iso)], cost='free (sieve)')
R('H25', 'balanced primes; gap ratio', 'Cell = sign of (next gap - previous gap): 0 smaller, 1 equal (balanced prime), 2 larger.', [('c', np.where((gn > 0) & (gp > 0), np.sign(gn - gp) + 1, -1))], cost='free (sieve)')
del gn, gp, iso
idx = np.arange(N, dtype=np.int64) + 5          # p = p_n (11 is the 5th prime)
R('H26', 'prime index n mod m, m = 2..16', 'Cell = n mod m where p is the n-th prime.', [(f'n%{m}=', idx % m) for m in range(2, 17)], cost='free (sieve)')
del idx
u = d['q2'].astype(np.float64) / p
prevnear = np.insert(near[:-1], 0, False).astype(np.int64); prevnear[0] = -1
ub = np.insert((u[:-1] * 50).astype(np.int64), 0, -1)
R('H27', 'serial dependence on the previous prime', 'Cell = previous prime was a near miss (0/1); and cell = floor(50*q(p_prev)/p_prev). Would enable cross-prime prediction.', [('prevnear=', prevnear), ('prevbin', ub)], cost='free if previous prime tested')
