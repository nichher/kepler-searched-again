"""Usage: injsum.py INJ.csv [INJ2.csv ...]: recovery table by Einstein timescale tE and peak S/N.
Recovery is end to end (production stage 1 on the full-mission row, then stages 2 and 3). Two figures are
given: over ALL injections (in-mask ones count as lost: the completeness of the search) and outside the mask."""
import sys
import csv, collections, numpy as np
r = [x for f in sys.argv[1:] for x in csv.DictReader(open(f))]
print(len(r), 'injections on', len({x['kic'] for x in r}), 'stars', dict(collections.Counter(x['why'] for x in r)))
tE = np.array([float(x['tE']) for x in r]); snr = np.array([float(x['snr']) for x in r]); rec = np.array([x['rec'] == 'True' for x in r])
r1 = np.array([x['rec_stage1'] == 'True' for x in r]); om = np.array([x['why'] != 'in-mask' for x in r])
print(f'in-mask share {1 - om.mean():.3f}')
print('rows: tE (Einstein timescale) bins; cols: peak S/N 5-20, 20-60, 60-300; final all / final outside mask / stage 1 outside mask')
for lo, hi in [(0.05, 0.15), (0.15, 0.5), (0.5, 1.5), (1.5, 3)]:
    row = []
    for slo, shi in [(5, 20), (20, 60), (60, 300)]:
        m = (tE >= lo) & (tE < hi) & (snr >= slo) & (snr < shi); mo = m & om
        row.append(f'{rec[m].mean():.2f}/{rec[mo].mean():.2f}/{r1[mo].mean():.2f} (n={m.sum()})')
    print(f'tE {lo}-{hi} d:', ' | '.join(row))
m = (tE >= 0.15) & (tE < 1.5) & (snr > 20)
print(f'tE 0.15-1.5 d, S/N > 20: all {rec[m].mean():.3f}, outside mask {rec[m & om].mean():.3f} (n={m.sum()})')
print('overall: final all', round(rec.mean(), 3), 'outside mask', round(rec[om].mean(), 3), 'stage 1 outside mask', round(r1[om].mean(), 3))
