"""Build hypotheses.md from results.jsonl (+ the hand-written cost-reduction log) and print the Bonferroni summary."""
import json, wf, math
rs = sorted((json.loads(l) for l in open(wf.RES)), key=lambda r: int(r['id'][1:]))
ids = [r['id'] for r in rs]; assert len(ids) == len(set(ids))
M = sum(r['ncells'] for r in rs); zs = wf.z_bonf(M)
real = [r for r in rs if r['id'] != 'H00']
hit = [r for r in rs if r['zmin'] < -zs]
L = []
L.append('# Hypothesis log: structural filters for the Wieferich search\n')
L.append(f'Exploration set: all {50847530:,} primes 11 <= p < 10^9. Statistic: near miss = |q(p)|/p < 0.01 with q(p) = (2^(p-1)-1)/p mod p taken in (-p/2, p/2). '
         'Null model: q(p) uniform on {0..p-1}, exact per-prime probability (2*ceil(p/100)-1)/p. Each hypothesis splits the primes into cells; z = (observed - expected)/sd per cell. '
         'A usable filter needs a cell with a near-miss **deficit**, i.e. a large negative z.\n')
L.append(f'- Hypotheses tested: **{len(real)}** (plus H00 calibration). Cells tested in total: **{M}**.')
L.append(f'- Bonferroni: a corrected z > 5 over {M} tests needs a raw |z| > **{zs:.2f}**.')
L.append(f'- Most negative cell: z = {min(r["zmin"] for r in rs):+.2f}. Most positive cell: z = {max(r["zmax"] for r in rs):+.2f}. Cells beyond the threshold: **{len(hit)}**.')
L.append('- Verdict column: FAIL = no cell reaches the threshold (no evidence of structure).\n')
L.append('| ID | Hypothesis | Test (cells) | Cells | min z (cell) | max z (cell) | chi2/df | Cost of the feature | Verdict |')
L.append('|---|---|---|---|---|---|---|---|---|')
for r in rs:
    v = 'calibration OK' if r['id'] == 'H00' else ('**PASS (explore)**' if r['zmin'] < -zs else 'FAIL')
    d = r['desc'] + (' _Note: ' + r['note'] + '._' if r['note'] else '')
    L.append(f"| {r['id']} | {r['name']} | {d} | {r['ncells']} | {r['zmin']:+.2f} ({r['zmin_cell']}) | {r['zmax']:+.2f} ({r['zmax_cell']}) | {r['chi2']/max(1,r['ncells']):.2f} | {r['cost']} | {v} |")
L.append('')
L.append(open('cost_log.md').read())
open('hypotheses.md', 'w').write('\n'.join(L))
allz = sum(r['chi2'] for r in rs)
print(len(real), 'hypotheses', M, 'cells', 'threshold', round(zs, 3), 'hits', len(hit), 'global chi2/df', round(allz / M, 3))
N = 50847530
for f in (0.5, 0.1, 0.01): print('min detectable relative deficit for a cell holding', f, 'of primes:', round(zs * math.sqrt(0.98 / (0.02 * f * N)) * 100, 2), '%')
