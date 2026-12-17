#!/usr/bin/env python3
"""Full-period false-alarm thresholds for the wobble search (odd_fap.py output) and what they do to the
planted-planet recovery of the pilot (inj2).

A blank light curve's score is its highest z over all periods (1-300 d) and both transit lengths. Stars with any
known transit, TCE or eclipsing binary in --known (and KIC 8739797, left out of the planted test too) are dropped,
since their peaks are real signals, not false alarms. Each star's real and flipped curves count as two runs, pooled;
the threshold is the 99 % (or 95 %) point of those runs, per method. inj2's z uses the same statistic (zspec over
+-0.1 dex) on the same period spacing, so the thresholds apply to it directly.

Optional flip veto (applied to blanks only): a peak does not count when the other flip of the same star has a peak
at least half as strong at the same period or a 2x/3x harmonic. A transit only dims, so a signal in both the real
and the flipped curve is star variability. Planted planets were not scored with it; their flipped curves carry no
planted signal, so the veto would rarely touch them (unless the host star's own variability sits at that period).

  python3 tools/analysis/odd_fap_table.py data/odd_full/fap02/fap.jsonl data/odd_pilot/results/inj2.jsonl \
      data/known/all_known_signals.csv
"""
import collections, csv, json, sys

import numpy as np

fap, inj, knownf = sys.argv[1], sys.argv[2], sys.argv[3]
kn = {8739797}
for r in csv.DictReader(open(knownf)):
    try:
        kn.add(int(r['kic']))
    except ValueError:
        pass
F = [json.loads(l) for l in open(fap)]
tops = collections.defaultdict(list)  # (kic, flip, method) -> top peaks over both durations
for r in F:
    if r.get('max_z') is not None:
        tops[(r['kic'], r['flip'], r['method'])] += [tuple(t) for t in r['top']]
allstars = sorted({r['kic'] for r in F})
stars = [k for k in allstars if k not in kn]


def harm(p, q):
    return any(abs(p - q * a) / p < 0.01 for a in (1, 2, 3, 0.5, 1 / 3))


def score(k, f, m, veto):
    best = 0.0
    for P, z, _ in tops[(k, f, m)]:
        if veto and any(harm(P, Q) for Q, zz, _ in tops[(k, 1 - f, m)] if zz >= 0.5 * z):
            continue
        best = max(best, z)
    return best


R = [r for r in map(json.loads, open(inj)) if r['kic'] != 8739797 and r['mes_target'] > 0]
print(f'{len(allstars)} blank stars, {len(allstars) - len(stars)} dropped for known signals; {len(stars)} x 2 runs')
print('pilot thresholds (narrow window): lin 10.45, tol1 4.63')
for veto in (False, True):
    for q in (0.99, 0.95):
        th = {m: float(np.quantile([score(k, f, m, veto) for k in stars for f in (0, 1)], q)) for m in ('lin', 'tol1')}
        print(f'\nflip veto {"on" if veto else "off"}, {round((1 - q) * 100)} % of blank runs cross: '
              f'lin z >= {th["lin"]:.2f}, tol1 z >= {th["tol1"]:.2f}')
        print('  planted planets found | wobble 0 / 1 / 2 / 4 transit lengths')
        for label, sel in (('MES 14-20', lambda r: 14 <= r['mes_target'] <= 20),
                           ('MES 8-10', lambda r: 8 <= r['mes_target'] <= 10)):
            for m in ('lin', 'tol1'):
                cells = []
                for v in (0, 1, 2, 4):
                    s = [r for r in R if r['amp_dur'] == v and sel(r)]
                    cells.append('%d/%d' % (sum((r[m + '_z'] or 0) >= th[m] for r in s), len(s)))
                print(f'  {label:9s} {m:5s}', '  '.join(cells))
