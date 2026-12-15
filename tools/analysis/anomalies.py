#!/usr/bin/env python3
"""Anomaly list (stretch goal 5): stars whose single-event lists look like nothing the transit search
is built for. Uses the same inputs as single_events.py (ses lines, shared-glitch intervals, DR25 TCE/KOI)
and flags, per star, after removing glitch times and known transits:

  dipper      >= 3 strong, long (>= 9 h template) events whose spacings fit no common period
              (Boyajian's-star-like dimming, disintegrating bodies, circumstellar material)
  deep_single one event with SES >= --deep not explained by any known signal (a lone eclipse: a
              long-period eclipsing binary, a large single-transiting object, or an occultation)
  wide_dip    an event whose best SES is in the longest templates and is much stronger there than in
              the shortest ones at the same time (a dip longer than the 15 h grid: long-period
              companion around an evolved star, or an exocomet-like tail)
  busy        many strong unexplained events (top-30 list saturated above --strong): very active or
              contaminated star, or a systematics-dominated light curve (useful mainly as a veto list)

Each row has a score to sort by within its category. This is a list of things to look at, not a
classification: run tools/analysis/vet_events.py on it and keep only events that pass. In the first 10k
stars the top "deep_single" events were all single-cadence outliers (some quality-flagged, some not) that
NASA's outlier removal let through; vet_events' median-based depth rejects those.
Usage: anomalies.py STARDIR [...] --glitches G_flagged.csv --tce dr25_tce.csv --koi dr25_koi.csv --out PREFIX
"""
import argparse, csv, math, os, sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import single_events as se   # noqa: E402  (same readers and known-signal logic)


def fits_period(times, tol=0.3):
    """True if the event times are consistent with one period (all gaps near integer multiples of the
    smallest gap, or of the smallest gap / 2 or / 3)."""
    ts = sorted(times)
    gaps = [b - a for a, b in zip(ts, ts[1:]) if b - a > 0.5]
    if len(gaps) < 2:
        return False
    g0 = min(gaps)
    for div in (1, 2, 3):
        p = g0 / div
        if p < 0.5:
            break
        if all(abs(g / p - round(g / p)) * p <= tol for g in gaps):
            return True
    return False


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('dirs', nargs='+')
    ap.add_argument('--glitches'); ap.add_argument('--glitch-pad', type=float, default=0.25)
    ap.add_argument('--tce'); ap.add_argument('--koi')
    ap.add_argument('--strong', type=float, default=8.0)
    ap.add_argument('--deep', type=float, default=30.0)
    ap.add_argument('--merge-days', type=float, default=0.5)
    ap.add_argument('--contrast', type=float, default=2.5, help='event SES / star noise floor')
    ap.add_argument('--out', default='anomalies')
    a = ap.parse_args()
    known = se.load_known(a.tce, a.koi)
    in_glitch, _ = se.load_glitches(a.glitches, a.glitch_pad)
    rows = []
    nstars = 0
    for kic, ev in se.read_stars(a.dirs):
        nstars += 1
        durs = sorted({e[1] for e in ev})
        if not durs:
            continue
        dmin, dmax = durs[0], durs[-1]
        keep = [e for e in ev if not in_glitch(e[4]) and not at_known(e[4], known.get(kic, ()))]
        strong = sorted((e for e in keep if e[3] >= a.strong), key=lambda e: e[4])
        # cluster across durations
        cl = []
        for e in strong:
            if cl and e[4] - cl[-1][-1][4] <= a.merge_days:
                cl[-1].append(e)
            else:
                cl.append([e])
        events = [max(c, key=lambda e: e[3]) for c in cl]
        if not events:
            continue
        nk = len(known.get(kic, ()))
        # the star's own noise floor per duration (median SES of ranks >= 10): a variable star has a high
        # floor, and its 'events' are just its variability; anomalies must stand out from it
        fl = defaultdict(list)
        for e in ev:
            if e[2] >= 10:
                fl[e[1]].append(e[3])
        floor = {d: sorted(v)[len(v) // 2] for d, v in fl.items() if len(v) >= 5}
        def contrast(e):
            f0 = floor.get(e[1])
            return e[3] / f0 if f0 and f0 > 0 else 0.0
        events = [e for e in events if contrast(e) >= a.contrast]
        if not events:
            continue
        long_ev = [e for e in events if e[1] >= 9]
        if len(long_ev) >= 3 and not fits_period([e[4] for e in long_ev]):
            rows.append(dict(kic=kic, category='dipper', score=round(sum(e[3] for e in long_ev), 1),
                             n_events=len(long_ev), times=' '.join(f'{e[4]:.3f}' for e in long_ev[:8]), known=nk))
        top = max(events, key=lambda e: e[3])
        others = [e for e in events if e is not top and e[3] >= 0.5 * top[3]]
        if top[3] >= a.deep and not others:
            rows.append(dict(kic=kic, category='deep_single', score=round(top[3], 1), n_events=len(events),
                             times=f'{top[4]:.3f}', known=nk))
        # wide dip: same time, longest-template SES >> shortest-template SES
        for e in events:
            if e[1] != dmax:
                continue
            short = [x[3] for x in keep if x[1] == dmin and abs(x[4] - e[4]) <= dmax / 48]
            s_short = max(short) if short else 0.0
            if e[3] >= a.strong and e[3] >= 5 * max(s_short, 1.0):
                rows.append(dict(kic=kic, category='wide_dip', score=round(e[3] / max(s_short, 1.0), 2),
                                 n_events=len(events), times=f'{e[4]:.3f}', known=nk))
                break
        nsat = sum(1 for e in keep if e[2] >= 25 and e[3] >= a.strong)
        if nsat >= 3:
            rows.append(dict(kic=kic, category='busy', score=nsat, n_events=len(events), times='', known=nk))
    order = {'dipper': 0, 'deep_single': 1, 'wide_dip': 2, 'busy': 3}
    rows.sort(key=lambda r: (order[r['category']], -float(r['score'])))
    with open(a.out + '.csv', 'w', newline='') as f:
        if rows:
            w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    cnt = defaultdict(int)
    for r in rows:
        cnt[r['category']] += 1
    print(f'{nstars} stars; ' + ', '.join(f'{k} {cnt[k]}' for k in order) + f' -> {a.out}.csv')
    return 0


def at_known(t, signals):
    return se.at_known_transit(t, signals)


if __name__ == '__main__':
    sys.exit(main())
