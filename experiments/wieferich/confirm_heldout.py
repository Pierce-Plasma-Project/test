"""Single pre-registered pass over the held-out range 1e9..1e10.
No exploration cell reached the Bonferroni threshold, so there is no rule to confirm.  This pass only
(a) checks calibration of the null model and (b) re-tests the six most extreme p-only exploration cells,
fixed below BEFORE the held-out file was read by any analysis.  Nothing is tuned here."""
import numpy as np, wf, math, json
R = np.memmap(wf.D + '/heldout.u64', dtype=np.uint64, mode='r').reshape(-1, 2)
def digsum(x, b):
    s = np.zeros(len(x), np.int64); x = x.copy()
    while x.any(): s += x % b; x //= b
    return s
F = [1, 2]
while F[-1] < 3 * 10**10: F.append(F[-1] + F[-2])
def zeck(x):
    x = x.copy(); w = np.zeros(len(x), np.int64)
    for f in reversed(F):
        m = x >= f; x -= np.where(m, f, 0); w += m
    return w
def inv32(p):
    x = p.astype(np.uint64); inv = x.copy()
    for _ in range(5): inv = (inv * (np.uint64(2) - x * inv)) & np.uint64(0xFFFFFFFF)
    return inv
def minus14(p, g=None):
    s = np.floor(np.sqrt(p.astype(np.float64))).astype(np.int64); s += (s * s < p); return s * s - p == 14
CELLS = {   # name: (exploration z, predicate(p, next_gap))
 'all primes':                    (None,  lambda p, g: np.ones(len(p), bool)),
 'H22 next gap = 36':             (+3.24, lambda p, g: g == 36),
 'H12 popcount(p^-1 mod 2^32)=19':(+3.22, lambda p, g: np.bitwise_count(inv32(p)) == 19),
 'H18 p = n^2 - 14':              (+3.07, minus14),
 'H04 base-11 digit sum = 21':    (-2.66, lambda p, g: digsum(p, 11) == 21),
 'H19 Zeckendorf weight = 18':    (-2.28, lambda p, g: zeck(p) == 18),
 'H03 base-5 digit sum = 35':     (-2.26, lambda p, g: digsum(p, 5) == 35),
}
acc = {k: [0, 0, 0.0, 0.0] for k in CELLS}; n = len(R); CH = 10_000_000
for s in range(0, n, CH):
    e = min(n, s + CH + 1); blk = np.array(R[s:e]); p = blk[:, 0].astype(np.int64); q = blk[:, 1].astype(np.int64)
    g = np.append(np.diff(p), -1); m = min(CH, n - s)
    p, q, g = p[:m], q[:m], g[:m]
    c = (p + 99) // 100; near = (q < c) | (p - q < c); pi = (2 * c - 1) / p
    for k, (_, f) in CELLS.items():
        mk = f(p, g); a = acc[k]; a[0] += int(mk.sum()); a[1] += int(near[mk].sum()); a[2] += float(pi[mk].sum()); a[3] += float((pi * (1 - pi))[mk].sum())
out = []
for k, (zx, _) in CELLS.items():
    a = acc[k]; z = (a[1] - a[2]) / math.sqrt(a[3]); out.append(dict(cell=k, z_explore=zx, n=a[0], obs=a[1], exp=a[2], z_heldout=z))
    print(f"{k:34s} explore z={zx}  held-out n={a[0]} obs={a[1]} exp={a[2]:.1f} z={z:+.2f}")
json.dump(out, open('heldout_result.json', 'w'), indent=1)
