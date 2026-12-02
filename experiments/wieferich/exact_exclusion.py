"""Exact (proved) exclusions.  p is Wieferich  <=>  p^2 | Phi_d(2) with d = ord_p(2)  (p | 2^d - 1, and p^2 | 2^d - 1 iff p^2 | Phi_d(2) for p not dividing d).
Hence p is certainly NOT Wieferich whenever Phi_d(2) < p^2.  This contains the known rule ord < 2 log2 p (2^d - 1 < p^2) and is strictly stronger,
because Phi_d(2) ~ 2^phi(d).  Count how many primes below 1e9 each rule removes."""
import numpy as np, wf, math
d = wf.load(); p = d['p'].astype(np.int64); idx = np.array(wf.feats()[:, 0]).astype(np.int64); o = (p - 1) // idx
def phi2(n):
    num = den = 1
    for e in range(1, n + 1):
        if n % e == 0:
            k = n // e; mu = 1; t = k; f = 2
            while f * f <= t:
                if t % f == 0:
                    t //= f
                    if t % f == 0: mu = 0; break
                    mu = -mu
                f += 1
            if mu and t > 1: mu = -mu
            if mu == 1: num *= 2 ** e - 1
            elif mu == -1: den *= 2 ** e - 1
    return num // den
old = int((o < 2 * np.log2(p)).sum())
cand = np.nonzero(o < 2000)[0]; new = []
for j in cand.tolist():
    pp, dd = int(p[j]), int(o[j]); P = phi2(dd); assert P % pp == 0
    if P < pp * pp: new.append(pp)
    else: assert (P % (pp * pp) == 0) == (pp in (1093, 3511))
print('primes 11 <= p < 1e9:', len(p))
print('excluded by ord < 2 log2 p        :', old)
print('excluded by Phi_ord(2) < p^2      :', len(new), ' largest:', max(new), ' 1093/3511 excluded:', 1093 in new, 3511 in new)
print('share of primes below 1e9 removed :', f'{len(new) / len(p):.2e}')
for lo, hi in ((10**6, 10**7), (10**7, 10**8), (10**8, 10**9)): print(f'  in [{lo:.0e},{hi:.0e}): {sum(lo <= x < hi for x in new)} of {int(((p >= lo) & (p < hi)).sum())}')
