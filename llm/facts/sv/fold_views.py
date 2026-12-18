#!/usr/bin/env python3
"""Folded light-curve views for the second-opinion vetter (tools/analysis/second_vetter.py).

For each row of a candidate CSV (kic, period_d, epoch_mjd, duration_h) this reads the cached Kepler long-cadence
light curves (vet_events.fetch, same cache as vet_periodic.py), keeps quality-0 cadences, removes a running median
per quarter with the candidate's transits excluded (vet_periodic.detrend), masks other known signals on the star
(--known, same file as vet_periodic) and writes fixed-length binned views:

  local   LOCAL_BINS bins over +-LOCAL_SPAN durations around the transit
  sec     SEC_BINS bins over +-LOCAL_SPAN durations around phase 0.5
  odd/even  LOCAL_BINS bins each, odd and even transits separately
  global  GLOBAL_BINS bins over the whole phase

Views are flux - 1 (relative units, negative = fainter); the classifier normalises them by the measured depth.
One CSV row per candidate: the input columns, n_points, depth_local (mean of the central bins), then
v_local_0.., v_sec_0.., v_odd_0.., v_even_0.., v_global_0... Empty bins are NaN. Errors are reported per row
in an 'error' column and never stop the run.
"""
import argparse, csv, os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vet_events import fetch  # noqa: E402
from vet_periodic import load_lc, detrend, other_mask  # noqa: E402

LOCAL_BINS, SEC_BINS, GLOBAL_BINS, LOCAL_SPAN = 41, 21, 101, 2.0


def binned(x, y, lo, hi, n):
    """median of y in n equal bins of x over [lo, hi); NaN where a bin is empty"""
    out = np.full(n, np.nan)
    m = np.isfinite(x) & np.isfinite(y) & (x >= lo) & (x < hi)
    if not m.any():
        return out
    idx = np.minimum(((x[m] - lo) / (hi - lo) * n).astype(int), n - 1)
    yv = y[m]
    order = np.argsort(idx, kind='stable')
    idx, yv = idx[order], yv[order]
    cuts = np.flatnonzero(np.diff(idx)) + 1
    for grp_i, grp_y in zip(np.split(idx, cuts), np.split(yv, cuts)):
        out[grp_i[0]] = np.median(grp_y)
    return out


def views(lc, P, t0, dur_h, others):
    t = lc['t']; f = lc['pdc']
    good = (lc['q'] == 0) & np.isfinite(t) & np.isfinite(f)
    dur = dur_h / 24.0
    ph = ((t - t0) / P + 0.5) % 1.0 - 0.5                     # phase in [-0.5, 0.5), transit at 0
    dt = ph * P                                                 # days from the nearest transit
    intr = np.abs(dt) < 1.0 * dur
    trend = detrend(t, np.where(good, f, np.nan), lc['qt'], intr, max(3.0 * dur, 0.75))
    r = f / trend - 1.0
    ok = good & np.isfinite(r)
    if others:
        ok &= ~other_mask(t, P, others)[0]             # skips entries at the candidate's own period and harmonics
    epoch = np.round(np.nan_to_num((t - t0) / P)).astype(np.int64)
    x = dt / dur                                                # in transit durations
    loc = binned(x[ok], r[ok], -LOCAL_SPAN, LOCAL_SPAN, LOCAL_BINS)
    ph2 = ((t - t0) / P) % 1.0 - 0.5                            # phase with the secondary (0.5) at 0
    sec = binned((ph2 * P / dur)[ok], r[ok], -LOCAL_SPAN, LOCAL_SPAN, SEC_BINS)
    odd = binned(x[ok & (epoch % 2 == 1)], r[ok & (epoch % 2 == 1)], -LOCAL_SPAN, LOCAL_SPAN, LOCAL_BINS)
    even = binned(x[ok & (epoch % 2 == 0)], r[ok & (epoch % 2 == 0)], -LOCAL_SPAN, LOCAL_SPAN, LOCAL_BINS)
    glob = binned(ph[ok], r[ok], -0.5, 0.5, GLOBAL_BINS)
    c = LOCAL_BINS // 2
    core = loc[c - 2:c + 3]
    depth = -np.nanmean(core) if np.isfinite(core).any() else np.nan
    return dict(n_points=int(ok.sum()), depth_local=depth), loc, sec, odd, even, glob


def read_known(path):
    known = {}
    if not path:
        return known
    for r in csv.DictReader(open(path)):
        try:
            known.setdefault(str(int(r['kic'])), []).append(
                (float(r['period_d']), float(r['epoch_mjd']), float(r['duration_h']) / 24))
        except (KeyError, ValueError):
            continue
    return known


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('candidates')
    ap.add_argument('--out', required=True)
    ap.add_argument('--cache', required=True)
    ap.add_argument('--known', default='')
    a = ap.parse_args()
    known = read_known(a.known)
    names = ([f'v_local_{i}' for i in range(LOCAL_BINS)] + [f'v_sec_{i}' for i in range(SEC_BINS)]
             + [f'v_odd_{i}' for i in range(LOCAL_BINS)] + [f'v_even_{i}' for i in range(LOCAL_BINS)]
             + [f'v_global_{i}' for i in range(GLOBAL_BINS)])
    rows = list(csv.DictReader(open(a.candidates)))
    base = list(rows[0].keys()) if rows else []
    with open(a.out, 'w', newline='') as fo:
        w = csv.writer(fo)
        w.writerow(base + ['n_points', 'depth_local', 'error'] + names)
        for row in rows:
            out = [row.get(k, '') for k in base]
            try:
                kic = int(row['kic']); P = float(row['period_d']); t0 = float(row['epoch_mjd']); dh = float(row['duration_h'])
                oth = known.get(str(kic), ())
                lc = load_lc(fetch(kic, a.cache))
                meta, *vs = views(lc, P, t0, dh, oth)
                out += [meta['n_points'], f"{meta['depth_local']:.6g}", '']
                out += [f'{v:.6g}' if np.isfinite(v) else '' for v in np.concatenate(vs)]
            except Exception as e:            # one bad star must not stop the run
                out += ['', '', f'error: {type(e).__name__}'] + [''] * len(names)
            w.writerow(out)
            fo.flush()


if __name__ == '__main__':
    main()
