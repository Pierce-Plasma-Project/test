"""Shared harness: load exploration data, define the near-miss statistic, run cell tests, log results."""
import numpy as np, json, math, os
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data')
RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results.jsonl')
T = 0.01                     # near miss: |q(p)|/p < T with q taken in (-p/2, p/2)

def load():
    r = np.fromfile(os.path.join(D, 'explore.u32'), dtype=np.uint32).reshape(-1, 5)
    return {k: np.ascontiguousarray(r[:, i]) for i, k in enumerate(['p', 'q2', 'q3', 'q5', 'q7'])}

def feats(name='feat.u32', w=12):
    return np.memmap(os.path.join(D, name), dtype=np.uint32, mode='r').reshape(-1, w)

def nearmiss(p, q):
    """near[i] and its exact null probability pi[i] when q is uniform on {0..p-1}."""
    p = p.astype(np.int64); q = q.astype(np.int64)
    c = (p + 99) // 100                      # ceil(T p):  q < T p  <=>  q < c   (p not a multiple of 100)
    near = (q < c) | (p - q < c)
    pi = (2 * c - 1) / p
    return near, pi

def cell_stats(cats, near, pi, minexp=50.0):
    """cats: int array, <0 = not in any cell.  Returns per-cell (label, n, obs, exp, z) for cells with exp >= minexp."""
    m = cats >= 0
    c = cats[m].astype(np.int64)
    K = int(c.max()) + 1 if c.size else 0
    n = np.bincount(c, minlength=K)
    obs = np.bincount(c, weights=near[m], minlength=K)
    ex = np.bincount(c, weights=pi[m], minlength=K)
    var = np.bincount(c, weights=(pi * (1 - pi))[m], minlength=K)
    out = []
    for k in range(K):
        if ex[k] >= minexp:
            out.append((k, int(n[k]), int(obs[k]), float(ex[k]), float((obs[k] - ex[k]) / math.sqrt(var[k]))))
    return out

def record(hid, name, desc, cells, cost='', note=''):
    """cells: list of (label, n, obs, exp, z).  Appends one hypothesis record to results.jsonl."""
    if cells:
        lo = min(cells, key=lambda t: t[4]); hi = max(cells, key=lambda t: t[4])
        chi2 = sum(t[4] ** 2 for t in cells)
    else:
        lo = hi = (None, 0, 0, 0.0, 0.0); chi2 = 0.0
    rec = dict(id=hid, name=name, desc=desc, ncells=len(cells), n=sum(t[1] for t in cells),
               zmin=lo[4], zmin_cell=str(lo[0]), zmin_n=lo[1], zmin_obs=lo[2], zmin_exp=lo[3],
               zmax=hi[4], zmax_cell=str(hi[0]), zmax_n=hi[1], chi2=chi2, cost=cost, note=note)
    with open(RES, 'a') as f: f.write(json.dumps(rec) + '\n')
    print(f"{hid:5s} {name[:46]:46s} cells={len(cells):5d} zmin={lo[4]:+6.2f} [{lo[0]}] zmax={hi[4]:+6.2f} [{hi[0]}] chi2/df={chi2/max(1,len(cells)):.3f}", flush=True)
    return rec

def run(hid, name, desc, catlist, near, pi, cost='', note='', minexp=50.0):
    """catlist: list of (prefix, cats) sub-tests that all belong to one hypothesis."""
    cells = []
    for pre, cats in catlist:
        cells += [(f"{pre}{k}", n, o, e, z) for k, n, o, e, z in cell_stats(cats, near, pi, minexp)]
    return record(hid, name, desc, cells, cost, note)

def qbins(x, nb):
    """equal-population bins of a real feature -> category ids 0..nb-1 (ties kept together)."""
    edges = np.quantile(x, np.linspace(0, 1, nb + 1)[1:-1])
    return np.searchsorted(edges, x, side='right')

def z_bonf(M, z0=5.0):
    """raw one-sided z needed so that the Bonferroni-corrected tail (M tests) still equals the z0 tail."""
    target = 0.5 * math.erfc(z0 / math.sqrt(2)) / M
    lo, hi = z0, 40.0
    for _ in range(200):
        mid = (lo + hi) / 2
        if 0.5 * math.erfc(mid / math.sqrt(2)) > target: lo = mid
        else: hi = mid
    return lo
