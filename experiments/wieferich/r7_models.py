"""Round 7: two heuristics disagree.  Random model: P(q_p(a) = 0) = 1/p, so about log log x Wieferich primes (infinitely many).
Gras (binomial law + Borel-Cantelli) and the function-field analogy (Voloch): probability effectively below 1/p, finitely many.
Test on data: zeros of q_p(a) by size of p, (i) bases 2, 3, 5, 7 for p < 1e9 from the stored quotients,
(ii) the 25 prime bases below 100 for p < 1e6."""
import numpy as np, wf, math
d = wf.load(); p = d['p'].astype(np.int64)
print('(i) bases 2, 3, 5, 7, primes 11 <= p < 1e9')
tot_o = tot_e = 0
for lo, hi in ((11, 10**3), (10**3, 10**5), (10**5, 10**7), (10**7, 10**9)):
    m = (p >= lo) & (p < hi); e = 4 * float((1.0 / p[m]).sum()); found = []
    for g in (2, 3, 5, 7):
        z = p[m & (d[f'q{g}'] == 0)]; found += [(g, int(x)) for x in z]
    print(f'   p in [{lo:.0e}, {hi:.0e}): observed {len(found)}, expected {e:.2f}   {found}')
    if lo >= 1000: tot_o += len(found); tot_e += e
pois = sum(math.exp(-tot_e) * tot_e ** k / math.factorial(k) for k in range(tot_o))
print(f'   p >= 1000: observed {tot_o}, expected {tot_e:.2f}; P(at least {tot_o} | 1/p model) = {1 - pois:.3f}')
bases = [b for b in range(2, 100) if all(b % q for q in range(2, int(b ** 0.5) + 1))]
N = 10**6; sv = bytearray([1]) * N; sv[0] = sv[1] = 0
for i in range(2, 1000):
    if sv[i]: sv[i * i::i] = bytearray(len(sv[i * i::i]))
ps = [i for i in range(101, N) if sv[i]]
print(f'(ii) {len(bases)} prime bases below 100, primes 101 <= p < 1e6')
for lo, hi in ((101, 10**3), (10**3, 10**4), (10**4, 10**5), (10**5, 10**6)):
    o = 0; e = 0.0
    for q in ps:
        if lo <= q < hi:
            q2 = q * q; e += len(bases) / q
            for b in bases: o += pow(b, q - 1, q2) == 1
    print(f'   p in [{lo:.0e}, {hi:.0e}): observed {o}, expected {e:.2f}, z = {(o - e) / math.sqrt(e):+.2f}')
