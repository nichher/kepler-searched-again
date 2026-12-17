#!/usr/bin/env python3
"""Catalogue-wide shared-glitch time mask from per-star event lists.

A real astrophysical event (transit, flare, microlensing, self-lensing pulse) happens on one star; a spacecraft
or detector artifact (attitude tweak, safe-mode recovery, thermal settling, momentum-dump side effects) shows up in
many stars at the same moment. This finds the moments when more stars than chance have a STRONG event at once.

Input: weird_features.py output (features.csv), whose dip_top / brt_top columns hold each star's five strongest
dip and brightening events as "time_bkjd:sigma:duration_d:rb_frac;...". (Any table of per-star event times and
strengths works: one row per star, events in those two columns.)

Test (per strength threshold S in --thresholds): count distinct stars with an event of strength >= S in windows
of --width days on two grids offset by half a width. Background = trimmed mean (top 10% of windows dropped) of the
same-threshold counts in the windows within --local-days before and after (the window itself excluded), floored at
--min-bg; flag when P(X >= count | Poisson(background)) < --p / (number of windows x thresholds tested), Bonferroni
over everything. Using several thresholds catches both "many stars with a modest event" (a module-wide glitch)
and "a few stars with huge events" (the BKJD 1104.6 case the plain count missed: nine stars at 50-9,000 sigma
against a background of ~88 weak events per half day). Flagged windows are merged (gap < --merge days) and padded
by --pad days into the mask.

Limits:
  - Only each star's 5 strongest dips and 5 strongest brightenings are seen; a shared event weaker than a star's
    5th strongest is invisible for that star, so the mask is conservative (misses weak shared events).
  - No CCD channel stratification: a glitch confined to one module needs more stars to reach significance.
  - Eclipsing binaries contribute many strong events, raising the background a little (conservative).
Output: PREFIX_intervals.csv (start, end, n_stars, best threshold, p, example KICs) and a summary of how much of
the mission is masked (time and long-cadence cadences, 29.4244 min).

Usage: glitch_mask.py features.csv --out PREFIX [--thresholds 8,15,30,100,300] [--width 0.5] [--p 0.01]
"""
import argparse, csv, math, sys
import numpy as np

CAD_D = 29.4244 / 1440.0


def poisson_sf(k, lam):
    """P(X >= k), X ~ Poisson(lam), computed in log space (no scipy)."""
    if k <= 0:
        return 1.0
    if lam <= 0:
        return 0.0
    # sum_{i>=k} e^-lam lam^i / i! ; terms decrease once i > lam
    logt = -lam + k * math.log(lam) - math.lgamma(k + 1)
    tot, i, t = 0.0, k, logt
    while True:
        tot += math.exp(t)
        i += 1
        t += math.log(lam) - math.log(i)
        if i > k + 10 and math.exp(t) < 1e-18 * max(tot, 1e-300):
            break
        if i > k + 100000:
            break
    return min(1.0, tot)


def load(path):
    ev = []   # (time, sigma, kic)
    for r in csv.DictReader(open(path)):
        for col in ('dip_top', 'brt_top'):
            for e in (r.get(col) or '').split(';'):
                p = e.split(':')
                if len(p) >= 2 and p[0]:
                    try:
                        ev.append((float(p[0]), abs(float(p[1])), int(r['kic'])))
                    except ValueError:
                        pass
    return np.array(ev)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('features'); ap.add_argument('--out', required=True)
    ap.add_argument('--thresholds', default='8,15,30,100,300'); ap.add_argument('--width', type=float, default=0.5)
    ap.add_argument('--local-days', type=float, default=15.0); ap.add_argument('--p', type=float, default=0.01)
    ap.add_argument('--min-bg', type=float, default=0.5); ap.add_argument('--merge', type=float, default=0.25)
    ap.add_argument('--pad', type=float, default=0.1)
    a = ap.parse_args()
    ev = load(a.features)
    if not len(ev):
        sys.exit('no events')
    t, s, k = ev[:, 0], ev[:, 1], ev[:, 2].astype(np.int64)
    t0, t1 = t.min() - a.width, t.max() + a.width
    ths = [float(x) for x in a.thresholds.split(',')]
    tests = []   # (start, n, lam, th, p, kics)
    nwin_total = 0
    for off in (0.0, a.width / 2):
        edges = np.arange(t0 + off, t1 + a.width, a.width)
        idx = np.digitize(t, edges) - 1
        nb = len(edges) - 1
        nwin_total += nb * len(ths)
        nloc = max(1, int(round(a.local_days / a.width)))
        for th in ths:
            m = s >= th
            # distinct stars per window
            pairs = np.unique(np.stack([idx[m], k[m]], 1), axis=0) if m.any() else np.zeros((0, 2), int)
            cnt = np.bincount(pairs[:, 0], minlength=nb)[:nb].astype(float) if len(pairs) else np.zeros(nb)
            for b in np.flatnonzero(cnt >= 2):
                lo, hi = max(0, b - nloc), min(nb, b + nloc + 1)
                nbh = np.concatenate([cnt[lo:b], cnt[b + 1:hi]])
                if len(nbh) > 4:
                    q = np.quantile(nbh, 0.9)
                    nbh = nbh[nbh <= q]
                lam = max(a.min_bg * (th <= ths[0]) + 1e-3, float(np.mean(nbh)) if len(nbh) else a.min_bg)
                lam = max(lam, 0.05)
                pv = poisson_sf(int(cnt[b]), lam)
                if pv < 1e-3:
                    sel = pairs[pairs[:, 0] == b, 1]
                    tests.append((edges[b], int(cnt[b]), lam, th, pv, sel[:12].tolist()))
    cut = a.p / nwin_total
    flag = [x for x in tests if x[4] < cut]
    flag.sort()
    merged = []
    for st, n, lam, th, pv, ks in flag:
        en = st + a.width
        if merged and st - a.pad <= merged[-1]['end'] + a.merge:
            g = merged[-1]; g['end'] = max(g['end'], en + a.pad)
            if pv < g['p']:
                g.update(n=n, th=th, p=pv, lam=lam, kics=ks)
        else:
            merged.append(dict(start=st - a.pad, end=en + a.pad, n=n, th=th, p=pv, lam=lam, kics=ks))
    # data gaps (no event from any star for >= 0.3 d): intervals within 1 d of one are thermal settling / restart
    # edges after downlinks and safe modes, which most searches already treat as gap edges; the rest are mid-data
    bins = np.arange(t.min(), t.max() + 0.1, 0.1); h, _ = np.histogram(t, bins); gaps = []; i = 0
    while i < len(h):
        if h[i] == 0:
            j = i
            while j < len(h) and h[j] == 0:
                j += 1
            if (j - i) * 0.1 >= 0.3:
                gaps.append((bins[i], bins[j]))
            i = j
        else:
            i += 1
    for g in merged:
        g['near_gap'] = int(any(g0 - 1.0 <= g['end'] and g['start'] <= g1 + 1.0 for g0, g1 in gaps))
    span = t.max() - t.min()
    with open(a.out + '_intervals.csv', 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['start_bkjd', 'end_bkjd', 'n_stars', 'threshold_sigma', 'background', 'p', 'near_gap', 'example_kics'])
        for g in merged:
            w.writerow([f"{g['start']:.3f}", f"{g['end']:.3f}", g['n'], g['th'], f"{g['lam']:.2f}", f"{g['p']:.2e}",
                        g['near_gap'], ' '.join(map(str, g['kics']))])
    dur = sum(g['end'] - g['start'] for g in merged)
    dmid = sum(g['end'] - g['start'] for g in merged if not g['near_gap'])
    print(f'{len(gaps)} data gaps >= 0.3 d; mid-data intervals {sum(1 for g in merged if not g["near_gap"])}, '
          f'{dmid:.1f} d ({100 * dmid / (t.max() - t.min()):.2f}%), ~{int(round(dmid / CAD_D))} long cadences')
    print(f'{len(ev)} events from {len(set(k.tolist()))} stars; {nwin_total} window tests; Bonferroni cut {cut:.2e}')
    print(f'{len(merged)} intervals, {dur:.1f} d of {span:.1f} d ({100 * dur / span:.2f}%), '
          f'~{int(round(dur / CAD_D))} long cadences')
    for T in (996.3, 1104.6, 1446.1, 1469.6):
        hit = [g for g in merged if g['start'] <= T <= g['end']]
        print(f'  BKJD {T}: {"masked" if hit else "NOT masked"}' + (f" (n={hit[0]['n']}, >= {hit[0]['th']} sigma)" if hit else ''))


if __name__ == '__main__':
    main()
