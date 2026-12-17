#!/usr/bin/env python3
"""Full-period false-alarm thresholds for the wobble search (odd_fap.py output) and what they do to the
planted-planet recovery of the pilot (inj2). A star counts as a false alarm when its highest z over all
periods (1-300 d) and both transit lengths reaches the threshold; the threshold is set so that about 1 % of
blank stars (real and flipped light curves pooled) cross it.

  python3 tools/analysis/odd_fap_table.py data/odd_full/fap01/fap.jsonl data/odd_pilot/results/inj2.jsonl
"""
import collections, json, sys

import numpy as np

fap, inj = sys.argv[1], sys.argv[2]
F = [json.loads(l) for l in open(fap)]
best = collections.defaultdict(float)  # (kic, flip, method) -> max z over both durations
for r in F:
    k = (r['kic'], r['flip'], r['method'])
    best[k] = max(best[k], r['max_z'])
th = {}
for m in ('lin', 'tol1'):
    z = np.array(sorted(v for (kic, f, mm), v in best.items() if mm == m))
    zr = np.array(sorted(v for (kic, f, mm), v in best.items() if mm == m and f == 0))
    zf = np.array(sorted(v for (kic, f, mm), v in best.items() if mm == m and f == 1))
    th[m] = float(np.quantile(z, 0.99))
    print(f'{m}: {len(zr)} real + {len(zf)} flipped star runs; max z real {zr.max():.2f}, flipped {zf.max():.2f}; '
          f'95%/99% of pooled: {np.quantile(z, 0.95):.2f}/{th[m]:.2f}')
    for zt in (6, 7, 8, 9, 10, 12):
        print(f'   z>={zt}: real {np.sum(zr >= zt)}  flipped {np.sum(zf >= zt)}')
R = [r for r in map(json.loads, open(inj)) if r['kic'] != 8739797 and r['mes_target'] > 0]
print('\nplanted planets found at the full-period 99 % threshold (pilot thresholds were lin 10.45, tol1 4.63)')
for label, sel in (('MES 14-20', lambda r: r['mes_target'] >= 14), ('MES 8-10', lambda r: r['mes_target'] < 14)):
    print(label, '| wobble 0 / 1 / 2 / 4 transit lengths')
    for m in ('lin', 'tol1'):
        cells = []
        for v in (0, 1, 2, 4):
            s = [r for r in R if r['amp_dur'] == v and sel(r)]
            cells.append('%d/%d' % (sum(r[m + '_z'] >= th[m] for r in s), len(s)))
        print('  %-5s' % m, '  '.join(cells))
