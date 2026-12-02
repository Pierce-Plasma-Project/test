"""H102: agnostic search.  Gradient-boosted trees on every filter-type feature at once (no other-base quotients),
trained on p < 7e8, scored on 7e8 <= p < 1e9.  If any combination of these features predicted near misses, the
validation AUC would exceed 0.5 and the lowest-scored primes would show a near-miss deficit."""
import numpy as np, wf, math, lightgbm as lgb, json
d = wf.load(); p = d['p'].astype(np.int64); near, pi = wf.nearmiss(d['p'], d['q2']); N = len(p)
rng = np.random.default_rng(7)
split = int(np.searchsorted(p, 7 * 10**8))
tr_pos = np.nonzero(near[:split])[0]; tr_neg = rng.choice(np.nonzero(~near[:split])[0], 3 * len(tr_pos), replace=False)
tr = np.sort(np.concatenate([tr_pos, tr_neg])); va = np.sort(rng.choice(np.arange(split, N), 3_000_000, replace=False))
rows = np.concatenate([tr, va]); pr = p[rows]; lp = np.log(pr.astype(np.float64))
F = wf.feats(); F2 = wf.feats('feat2.u32', 4); G = wf.feats('feat3.u32', 16)
take = lambda M, c: M[:, c][rows].astype(np.float64)
class Cols(dict):
    def __setitem__(self, k, v): super().__setitem__(k, np.asarray(v, dtype=np.float32))      # keep columns as float32: 88 float64 columns do not fit in 15 GB
X = Cols()
for k in range(1, 30): X[f'bit{k}'] = (pr >> k) & 1
for l in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97): X[f'mod{l}'] = pr % l
X['fraclog2'] = np.log2(pr) % 1; X['popcount'] = np.bitwise_count(pr.astype(np.uint64))
gd = np.diff(p); X['gap_next'] = np.append(gd, 0)[rows]; X['gap_prev'] = np.insert(gd, 0, 0)[rows]; del gd
X['log_idx2'] = np.log(take(F, 0)); X['om_pm1'] = take(F, 1); X['smooth_pm1'] = np.log(take(F, 2)) / lp; X['om_pp1'] = take(F, 3); X['smooth_pp1'] = np.log(take(F, 4)) / lp
X['sqflags'] = take(F, 5); a = take(F, 6); b = take(F, 7); X['a_angle'] = a / np.sqrt(pr); X['a_mod16'] = a % 16; X['b_mod64'] = b % 64
X['x2_angle'] = take(F, 8) / np.sqrt(pr); X['x3_angle'] = take(F, 9) / np.sqrt(pr); X['ord_v2'] = take(F, 11)
X['lpr'] = take(F2, 0); X['log_idx3'] = np.log(take(F2, 1)); X['log_pell_idx'] = np.log(take(F2, 2)); X['2p-1prime'] = take(F2, 3)
fl = take(G, 0).astype(np.int64)
for t, nm in enumerate(('binrev_prime', 'decrev_prime', '4p+1', '6p+1', '8p+1', '10p+1', '12p+1')): X[nm] = (fl >> t) & 1
X['roots3'] = take(G, 1); X['roots4'] = take(G, 2); X['roots5'] = take(G, 3)
for c, nm in ((4, 'log_idx5'), (5, 'log_idx7'), (6, 'log_idx10'), (9, 'log_fib_idx')): X[nm] = np.log(take(G, c))
X['n_p+2^k'] = np.bitwise_count(take(G, 7).astype(np.uint64)); X['n_p-2^k'] = np.bitwise_count(take(G, 8).astype(np.uint64))
X['tau_pm1'] = take(G, 12); X['tau_pp1'] = take(G, 13); X['smooth2_pm1'] = np.log(np.maximum(take(G, 14), 1)) / lp; oo = take(G, 15).astype(np.int64); X['om_ord'] = oo & 255; X['ord_prime'] = oo >> 8
names = list(X); M = np.empty((len(rows), len(names)), np.float32)
for i, k in enumerate(names): M[:, i] = X[k]
del X
y = near[rows].astype(np.int8); ntr = len(tr)
m = lgb.train(dict(objective='binary', learning_rate=0.05, num_leaves=63, bagging_fraction=0.8, bagging_freq=1, feature_fraction=0.8, min_data_in_leaf=200, verbose=-1, num_threads=4),
              lgb.Dataset(M[:ntr], label=y[:ntr], feature_name=names), num_boost_round=300)
def auc(s, yy):
    r = np.argsort(np.argsort(s, kind='stable'), kind='stable') + 1.0; n1 = yy.sum(); n0 = len(yy) - n1      # ties are negligible for continuous scores
    return (r[yy == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0), math.sqrt((n1 + n0 + 1) / (12.0 * n1 * n0))
s_tr = m.predict(M[:ntr]); s_va = m.predict(M[ntr:]); yv = y[ntr:].astype(bool); piv = pi[va]
A_tr, _ = auc(s_tr, y[:ntr]); A, se = auc(s_va, y[ntr:])
print(f'features: {len(names)}   train rows: {ntr}   validation rows: {len(va)}')
print(f'train AUC      = {A_tr:.4f}  (overfit to noise, as expected)')
print(f'validation AUC = {A:.5f} +- {se:.5f}   z = {(A - 0.5) / se:+.2f}')
cells = [('validation AUC vs 0.5', len(va), int(yv.sum()), 0.0, (A - 0.5) / se)]
for frac in (0.01, 0.1, 0.5):
    lo = s_va <= np.quantile(s_va, frac); e = piv[lo].sum(); z = (yv[lo].sum() - e) / math.sqrt((piv[lo] * (1 - piv[lo])).sum())
    print(f'lowest-scored {frac:.0%} of validation primes: near misses {int(yv[lo].sum())} vs {e:.1f} expected, z = {z:+.2f}')
    cells.append((f'lowest-scored {frac:.0%}', int(lo.sum()), int(yv[lo].sum()), float(e), float(z)))
wf.record('H102', 'gradient-boosted model on all 94 filter-type features', 'LightGBM (300 trees) trained on p < 7e8 to predict near misses from bits, residues, gaps, orders/indices, factor structure, quadratic forms, splitting types; scored on 3M unseen primes in [7e8, 1e9). Cells: validation AUC against 0.5; near-miss rate among the lowest-scored 1 %, 10 %, 50 %.', cells, cost='most features cost more than the test', note='out-of-sample within the exploration range; catches feature interactions that single-feature cells cannot')
