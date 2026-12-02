"""H103: is q(p) ever 'algebraically determined'?  A proved exclusion arises when q(p) has a closed form
(e.g. q = -k/d for small order d).  Look for any such family empirically: primes where m*q(p) mod p is tiny for
some small multiplier m <= 32, i.e. q(p) = a/m mod p with |a| <= 100.  Compare with uniform surrogates on the same primes."""
import numpy as np, wf, math, json
A, MM = 100, 32
R = np.memmap(wf.D + '/heldout.u64', dtype=np.uint64, mode='r').reshape(-1, 2); rng = np.random.default_rng(99)
def count(p, q):
    best = np.full(len(p), np.iinfo(np.int64).max)
    for m in range(1, MM + 1):
        r = (m * q) % p; best = np.minimum(best, np.minimum(r, p - r))
    return best
obs = sur = n = 0; hits = []
d = wf.load(); blocks = [(d['p'].astype(np.int64), d['q2'].astype(np.int64))]
def proc(p, q):
    global obs, sur, n
    k = p >= 10**6; p = p[k]; q = q[k]; n += len(p)
    b = count(p, q); obs += int((b <= A).sum()); j = np.nonzero(b <= 1)[0]; hits.extend(zip(p[j].tolist(), q[j].tolist()))
    sur += int((count(p, (rng.random(len(p)) * p).astype(np.int64)) <= A).sum())
proc(*blocks[0]); del d, blocks
CH = 20_000_000
for s in range(0, len(R), CH):
    blk = np.array(R[s:s + CH]); proc(blk[:, 0].astype(np.int64), blk[:, 1].astype(np.int64))
z = (obs - sur) / math.sqrt(obs + sur)
print(f'primes 1e6 <= p < 1e10: {n}')
print(f'primes with |m q mod p| <= {A} for some m <= {MM}:  observed {obs}   uniform surrogate {sur}   z = {z:+.2f}')
print('cases with |m q mod p| <= 1:', len(hits))
for p, q in hits[:40]:
    m = next(m for m in range(1, MM + 1) if min((m * q) % p, p - (m * q) % p) <= 1); r = (m * q) % p; r = r if r <= 1 else r - p
    print(f'   p = {p}   q = {r}/{m} mod p')
wf.record('H103', 'q(p) equal to a small rational a/m mod p', f'Primes 1e6 <= p < 1e10 ({n}). Count of primes with |m*q(p) mod p| <= {A} for some m <= {MM}, against uniform surrogates on the same primes. A family with a closed-form quotient (the source of every proved exclusion) would show up as an excess.',
          [('observed vs surrogate', n, obs, float(sur), z)], cost='needs q (diagnostic, not a filter)', note='two-sample Poisson z; uses both ranges, cell fixed in advance')
