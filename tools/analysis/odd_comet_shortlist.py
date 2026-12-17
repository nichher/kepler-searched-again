#!/usr/bin/env python3
"""Shortlist of comet-like (lopsided) dips from the full comet search, with the same cuts applied to the
flipped light curves so the flipped count estimates how many of the real ones are noise.

Cuts, for each flip f (0 real, 1 flipped) separately:
  - lopsided: asym >= 0.5 x SES; SES between --smin and --smax (very deep dips are eclipses, not comets)
  - not in a shared-time bin (bad_times.txt from odd_comet_summary.py: dips many stars share are spacecraft effects)
  - the star has no known planet, TCE or eclipsing binary (data/known/all_known_signals.csv)
  - the same star's other flip has no lopsided dip above --fmax (a star that dips both ways is just noisy)
  - at most --nmax such dips on the star (exocomets so far show a handful; many means a variable star)

  python3 tools/analysis/odd_comet_shortlist.py --dir data/odd_full/comet01 --known data/known/all_known_signals.csv
"""
import argparse, collections, csv, gzip, os


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--dir', required=True); ap.add_argument('--known', required=True)
    ap.add_argument('--smin', type=float, default=20); ap.add_argument('--smax', type=float, default=300)
    ap.add_argument('--fmax', type=float, default=10, help='events file holds SES>=10 only, so lower values cut nothing extra'); ap.add_argument('--nmax', type=int, default=3)
    ap.add_argument('--bin', type=float, default=0.5)
    a = ap.parse_args()
    known = set()
    with open(a.known) as f:
        for r in csv.DictReader(f):
            try:
                known.add(int(r['kic']))
            except ValueError:
                pass
    bad = set()
    with open(os.path.join(a.dir, 'bad_times.txt')) as f:
        for line in f:
            if not line.startswith('#'):
                bad.add(round(float(line.split()[0]) / a.bin))
    ev = []
    best = collections.defaultdict(float)
    with gzip.open(os.path.join(a.dir, 'events_ses10.csv.gz'), 'rt') as f:
        for r in csv.DictReader(f):
            kic, flip, t = int(r['kic']), int(r['flip']), float(r['t_bkjd'])
            ses, asym = float(r['ses']), float(r['asym'])
            if asym < 0.5 * ses or int(t // a.bin) in bad:
                continue
            best[(kic, flip)] = max(best[(kic, flip)], ses)
            ev.append((kic, flip, t, ses, asym, float(r['tau_d'])))
    out = {}
    for flip in (0, 1):
        s = [e for e in ev if e[1] == flip and a.smin <= e[3] <= a.smax and e[0] not in known
             and best.get((e[0], 1 - flip), 0) < a.fmax]
        n = collections.Counter(e[0] for e in s)
        out[flip] = [e for e in s if n[e[0]] <= a.nmax]
    nr, nf = len(set(e[0] for e in out[0])), len(set(e[0] for e in out[1]))
    print(f'cuts: SES {a.smin}-{a.smax}, other flip < {a.fmax}, <= {a.nmax} dips per star')
    print(f'stars: real {nr}, flipped {nf}  (dips: real {len(out[0])}, flipped {len(out[1])})')
    print('  (stars per SES band below can appear in two bands; totals above are unique stars)')
    for lo, hi in ((20, 30), (30, 50), (50, 100), (100, 300)):
        r = len({e[0] for e in out[0] if lo <= e[3] < hi}); fl = len({e[0] for e in out[1] if lo <= e[3] < hi})
        print(f'   SES {lo}-{hi}: real {r} stars, flipped {fl}')
    for lo in (50, 100):
        r = len({e[0] for e in out[0] if e[3] >= lo}); fl = len({e[0] for e in out[1] if e[3] >= lo})
        print(f'   SES >= {lo} (unique stars): real {r}, flipped {fl}')
    path = os.path.join(a.dir, f'shortlist_ses{a.smin:g}.csv')
    with open(path, 'w') as f:
        w = csv.writer(f); w.writerow(['kic', 't_bkjd', 'ses', 'asym', 'tau_d', 'flipped_best_ses'])
        for e in sorted(out[0], key=lambda e: -e[3]):
            w.writerow([e[0], e[2], e[3], e[4], e[5], best.get((e[0], 1), 0)])
    print('wrote', path)


if __name__ == '__main__':
    main()
