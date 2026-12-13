"""Recovery of DR25 TCEs as defined in FREEZE.md ("How the pilot will be judged").
Usage: pilot_recovery.py dr25_tce.csv UNPACKED_DIR [--passes N] [--list]
UNPACKED_DIR holds status.txt and fold.txt from tools/analysis/unpack_results.sh.
A TCE is recovered when a tce line of its star (MES >= 7.1) has a period within 0.1 % of the TCE's and
the two transit windows overlap (epoch difference modulo the period < half the sum of the durations).
Misses get one category: failed/fallback, harmonic only, epoch wrong, passes used up, not detected."""
import csv, sys, collections, argparse
ap = argparse.ArgumentParser()
ap.add_argument('tce_csv'); ap.add_argument('dir')
ap.add_argument('--passes', type=int, default=6, help='KR_PASSES of the run')
ap.add_argument('--thr', type=float, default=7.1)
ap.add_argument('--list', action='store_true', help='print every TCE')
a = ap.parse_args()
BKJD_TO_MJD = 2454833.0 - 2400000.5
tces = collections.defaultdict(list)
for r in csv.DictReader(open(a.tce_csv)):
    tces[int(r['kepid'])].append(dict(n=int(r['tce_plnt_num']), P=float(r['tce_period']), E=float(r['tce_time0bk']) + BKJD_TO_MJD,
                                      dur=float(r['tce_duration']), mes=float(r['tce_max_mult_ev'])))
status = {}
for line in open(f'{a.dir}/status.txt'):
    f = line.split()
    if f: status[int(f[0])] = f[1] + ('' if f[1] != 'fallback' else ' ' + f[2])
det = collections.defaultdict(list)      # kic -> [(pass, dur, mes, P, E, nev, sesmax, mes_wo)]
for line in open(f'{a.dir}/fold.txt'):
    f = line.split()
    if f and f[0] == 'tce':
        det[int(f[1])].append((int(f[2]), float(f[3]), float(f[4]), float(f[5]), float(f[6]),
                               int(f[7]) if len(f) > 7 else -1, float(f[8]) if len(f) > 8 else 0, float(f[9]) if len(f) > 9 else 0))
def per_close(p, q): return abs(p / q - 1) < 1e-3
def overlap(t, d):
    dt = ((d[4] - t['E']) / t['P'] + 0.5) % 1.0 - 0.5
    return abs(dt * t['P'] * 24) < 0.5 * (t['dur'] + d[1])
rows, cat = [], collections.Counter()
by = collections.defaultdict(lambda: [0, 0])
def mes_bin(m): return '7.1-10' if m < 10 else ('10-20' if m < 20 else '>20')
for k in sorted(status):
    for t in sorted(tces.get(k, []), key=lambda t: t['n']):
        ds = [d for d in det[k] if d[2] >= a.thr]
        hit = [d for d in ds if per_close(d[3], t['P']) and overlap(t, d)]
        if hit: c = f'pass {min(d[0] for d in hit)}'
        elif not status[k].startswith('ok'): c = 'failed/fallback'
        elif any(per_close(d[3], t['P']) for d in ds): c = 'epoch wrong'
        elif any(per_close(d[3], t['P'] * m) for d in ds for m in (1 / 3, 0.5, 2, 3)): c = 'harmonic only'
        elif sum(1 for d in det[k] if d[2] >= a.thr) >= a.passes: c = 'passes used up'
        else: c = 'not detected'
        rec = c.startswith('pass')
        cat['recovered' if rec else c] += 1
        for key in ('all', 'first TCE' if t['n'] == 1 else 'later TCEs', 'MES ' + mes_bin(t['mes'])):
            by[key][0] += 1; by[key][1] += rec
        rows.append(f"{k:>9} {t['n']:>2} P={t['P']:>11.5f} d dur={t['dur']:5.2f} h MES={t['mes']:>8.2f} | {c}")
if a.list: print('\n'.join(rows))
nst = len(status); nok = sum(1 for s in status.values() if s.startswith('ok'))
print(f"stars {nst}: ok {nok}, fallback {sum(1 for s in status.values() if s.startswith('fallback'))}, "
      f"failed {sum(1 for s in status.values() if s.startswith('fail'))}; with DR25 TCEs {sum(1 for k in status if k in tces)}")
for key in ['all', 'first TCE', 'later TCEs', 'MES 7.1-10', 'MES 10-20', 'MES >20']:
    n, r = by[key]
    if n: print(f"  {key:<11} {r:>5} of {n:>5} recovered ({100 * r / n:.1f} %)")
print('  outcomes: ' + ', '.join(f'{k} {v}' for k, v in cat.most_common()))
