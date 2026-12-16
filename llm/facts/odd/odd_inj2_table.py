"""Recovery table for the unusual-transits pilot's second planted test (docs/odd_transits_pilot.md).
Threshold per method = second-highest z in the blank runs (~1 % false alarms). KIC 8739797 is dropped:
it has a real ~6-day stellar signal, so its 'blank' runs are not blank."""
import json, sys
path = sys.argv[1] if len(sys.argv) > 1 else 'data/odd_pilot/results/inj2.jsonl'
R = [r for r in map(json.loads, open(path)) if r['kic'] != 8739797]
nul = [r for r in R if r['mes_target'] == 0]
inj = [r for r in R if r['mes_target'] > 0]
M = ['lin', 'tol1', 'tol3', 'qats']
th = {m: sorted(r[m + '_z'] for r in nul)[-2] for m in M}
print(len(nul), 'blank,', len(inj), 'planted; thresholds', {k: round(v, 2) for k, v in th.items()})
for label, sel in (('MES 14-20', lambda r: r['mes_target'] >= 14), ('MES 8-10', lambda r: r['mes_target'] < 14)):
    print(label, '| wobble 0 / 1 / 2 / 4 transit lengths')
    for m in M:
        cells = []
        for v in (0, 1, 2, 4):
            s = [r for r in inj if r['amp_dur'] == v and sel(r)]
            cells.append('%d/%d' % (sum(r[m + '_z'] >= th[m] for r in s), len(s)))
        print('  %-5s' % m, '  '.join(cells))
