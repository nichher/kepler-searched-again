#!/usr/bin/env python3
"""Single- and double-transit candidates from the per-star single-event lists.

NASA's TPS needs at least 3 transits, so a planet with 1 or 2 transits in the 4-year Kepler data
(periods longer than ~2 years, or 1-2 transits falling in gaps) is never a TCE. Their transits are
still in each star's single-event list (kr_search with KR_SES_PEAKS=N):
    ses <kic> <dur_h> <rank> <ses> <time_mjd> [<edge>]

Per star:
  1. Events with SES >= --min-ses, not flagged edge (unless --keep-edge), outside every shared-glitch
     interval (shared_glitches.py *_flagged.csv, padded by --glitch-pad days).
  2. Events at a predicted transit of a known DR25 TCE or KOI of the same star are removed (window
     +-max(1.5 x duration, 0.25 d)): those signals are already known.
  3. Events from different durations and ranks within --merge-days are one event (keeps the best SES
     and its duration).
  4. Noise floor: the median SES of the star's own lower-ranked peaks (rank >= 10) at the event's
     duration. A real single transit stands out against it; a noisy star has many similar peaks.
Candidates:
  single: exactly one event with SES >= --strong and >= --contrast x the noise floor, and no other
          event above --second x its SES.
  double: exactly two such events with SES within a factor --pair-ratio and best durations within a
          factor 2; the separation is the period or a multiple of it.
Output: PREFIX_single.csv, PREFIX_double.csv, ranked by contrast; plus a summary. Candidates only:
each needs a look at the light curve (shape, odd/even, centroid) before it means anything.
"""
import argparse, bisect, csv, glob, math, os, statistics, sys
from collections import defaultdict

BKJD_TO_MJD = 2454833.0 - 2400000.5


def load_known(tce_csv, koi_csv):
    known = defaultdict(list)   # kic -> [(period_d, t0_mjd, dur_h, mes)]
    for path, kp, kt, kd, km in ((tce_csv, 'tce_period', 'tce_time0bk', 'tce_duration', 'tce_max_mult_ev'),
                                 (koi_csv, 'koi_period', 'koi_time0bk', 'koi_duration', 'koi_max_mult_ev')):
        if not path:
            continue
        with open(path) as f:
            for r in csv.DictReader(f):
                try:
                    p, t0, d = float(r[kp]), float(r[kt]) + BKJD_TO_MJD, float(r[kd] or 3)
                    try:
                        mes = float(r.get(km) or 0)
                    except ValueError:
                        mes = 0.0
                except (ValueError, KeyError, TypeError):
                    continue
                if p > 0 and math.isfinite(p) and math.isfinite(t0):
                    known[int(r['kepid'])].append((p, t0, d, mes))
    return known


def at_known_transit(t, signals):
    for p, t0, d, mes in signals:
        # a very strong known signal (deep eclipse) rings through the whitening filter for days:
        # its single-event peaks can sit well away from the eclipse itself
        w = max(1.5 * d / 24.0, 0.25) + (3.0 if mes > 100 else 1.0 if mes > 30 else 0.0)
        ph = (t - t0) / p
        if abs(ph - round(ph)) * p <= w:
            return True
    return False


def load_glitches(path, pad):
    iv = []
    if path:
        with open(path) as f:
            for r in csv.DictReader(f):
                iv.append((float(r['start_mjd']) - pad, float(r['end_mjd']) + pad))
    iv.sort()
    starts = [a for a, _ in iv]
    def inside(t):
        i = bisect.bisect_right(starts, t) - 1
        return i >= 0 and t <= iv[i][1]
    return inside, len(iv)


def read_stars(dirs):
    for d in dirs:
        for f in glob.glob(os.path.join(d, '**', '*.txt'), recursive=True):
            ev = []
            with open(f, errors='replace') as fh:
                for line in fh:
                    if not line.startswith('ses '):
                        continue
                    p = line.split()
                    if len(p) not in (6, 7):
                        continue
                    try:
                        kic, dur, rank, ses, t = int(p[1]), float(p[2]), int(p[3]), float(p[4]), float(p[5])
                    except ValueError:
                        continue
                    if math.isfinite(ses) and math.isfinite(t):
                        ev.append((kic, dur, rank, ses, t, len(p) == 7 and p[6] == '1'))
            if ev:
                yield ev[0][0], ev


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('dirs', nargs='+')
    ap.add_argument('--glitches', help='shared_glitches *_flagged.csv')
    ap.add_argument('--glitch-pad', type=float, default=0.25)
    ap.add_argument('--tce', help='DR25 TCE csv (kepid,tce_period,tce_time0bk,tce_duration,...)')
    ap.add_argument('--koi', help='DR25 KOI csv (kepid,koi_period,koi_time0bk,koi_duration,...)')
    ap.add_argument('--min-ses', type=float, default=7.1)
    ap.add_argument('--strong', type=float, default=8.0)
    ap.add_argument('--contrast', type=float, default=1.6)
    ap.add_argument('--second', type=float, default=0.75)
    ap.add_argument('--pair-ratio', type=float, default=1.5)
    ap.add_argument('--merge-days', type=float, default=0.5)
    ap.add_argument('--keep-edge', action='store_true')
    ap.add_argument('--out', default='single_events')
    a = ap.parse_args()

    known = load_known(a.tce, a.koi)
    in_glitch, nglitch = load_glitches(a.glitches, a.glitch_pad)
    singles, doubles = [], []
    nstars = n_noisy = 0
    for kic, ev in read_stars(a.dirs):
        nstars += 1
        floor = defaultdict(list)
        for _, dur, rank, ses, t, edge in ev:
            if rank >= 10:
                floor[dur].append(ses)
        floor = {d: statistics.median(v) for d, v in floor.items() if v}
        cand = []
        for _, dur, rank, ses, t, edge in ev:
            if ses < a.min_ses or (edge and not a.keep_edge) or in_glitch(t):
                continue
            if at_known_transit(t, known.get(kic, ())):
                continue
            cand.append((t, ses, dur))
        cand.sort()
        merged = []   # [t, ses, dur]
        for t, ses, dur in cand:
            if merged and t - merged[-1][0] <= a.merge_days:
                if ses > merged[-1][1]:
                    merged[-1] = [t, ses, dur]
            else:
                merged.append([t, ses, dur])
        if not merged:
            continue
        def contrast(e):
            fl = floor.get(e[2])
            return e[1] / fl if fl and fl > 0 else float('nan')
        strong = [e for e in merged if e[1] >= a.strong and contrast(e) >= a.contrast]
        strong.sort(key=lambda e: -e[1])
        if not strong:
            continue
        top = strong[0]
        others = [e for e in merged if e is not top and e[1] >= a.second * top[1]]
        if len(strong) == 1 and not others:
            singles.append(dict(kic=kic, time_mjd=round(top[0], 4), ses=top[1], dur_h=top[2],
                                floor=floor.get(top[2]), contrast=round(contrast(top), 2),
                                n_events=len(merged), known=len(known.get(kic, ()))))
        elif len(strong) == 2:
            b = strong[1]
            peers = [e for e in merged if e is not top and e is not b and e[1] >= a.second * b[1]]
            if (top[1] / b[1] <= a.pair_ratio and max(top[2], b[2]) / min(top[2], b[2]) <= 2 and not peers):
                doubles.append(dict(kic=kic, t1_mjd=round(min(top[0], b[0]), 4), t2_mjd=round(max(top[0], b[0]), 4),
                                    sep_d=round(abs(top[0] - b[0]), 3), ses1=top[1], ses2=b[1],
                                    dur1_h=top[2], dur2_h=b[2],
                                    contrast=round(min(contrast(top), contrast(b)), 2),
                                    n_events=len(merged), known=len(known.get(kic, ()))))
            else:
                n_noisy += 1
        else:
            n_noisy += 1
    singles.sort(key=lambda r: -r['contrast'] if math.isfinite(r['contrast']) else 0)
    doubles.sort(key=lambda r: -r['contrast'] if math.isfinite(r['contrast']) else 0)
    for name, rows in (('single', singles), ('double', doubles)):
        with open(f'{a.out}_{name}.csv', 'w', newline='') as f:
            if rows:
                w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    print(f'{nstars} stars; {nglitch} glitch intervals masked; {len(known)} stars with known TCE/KOI signals; '
          f'{len(singles)} single-event and {len(doubles)} double-event candidates; '
          f'{n_noisy} stars with 3+ strong events or unmatched pairs (not candidates here)')
    return 0


if __name__ == '__main__':
    sys.exit(main())
