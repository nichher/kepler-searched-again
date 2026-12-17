#!/usr/bin/env python3
"""Weirdness-search pilot, step 1: per-star features of a Kepler light curve, after removing known
instrument effects.

Input: CACHE/<kic>.npz from weird_fetch.py (TIME, PDCSAP and SAP flux, SAP_QUALITY, quarter).

Glitch filter (before any feature is computed):
  - cadences flagged by the spacecraft: attitude tweak, safe mode, coarse point, Earth point, momentum dump
    (desat), manual exclude, Argabrightening, detector anomaly, no fine point, no data (bits 1, 2, 4, 8, 32,
    128, 2048, 8192, 16384, 32768); NaN flux;
  - the first 0.5 d after every gap longer than 0.5 d (quarter starts, safe modes, downlinks: thermal settling);
  - lone outliers: a cadence more than 6 noise units from its neighbours' median when both neighbours are
    normal (cosmic rays and other single-cadence hits);
  - each quarter is divided by its median, so PDC's per-quarter offsets do not count as variability.
  Rolling-band (bits 65536/131072) cadences are kept, but every dip or brightening event records the fraction
  of its cadences carrying those flags, and the season test below records whether the variability follows
  the CCD the star lands on.

Features (noise unit s = robust scatter of point-to-point differences / sqrt 2):
  amp         log10 of the 1-99 percentile range of the flux, in ppm
  amp_snr     log10 of that range over s (how far above the noise the variability is)
  skew        Bowley skew of the flux (negative: dips dominate; positive: brightenings dominate)
  tail        (99.5 - 0.5 percentile) / (84 - 16 percentile): heavy tails = rare large events
  vn          von Neumann ratio (smooth slow variability: small; white noise: 2)
  per_frac    fraction of the variance removed by the best periodic model (fold at the strongest
              Lomb-Scargle period and twice it, 0.05-40 d; 1 = a clean periodic variable)
  per_p       that period (days, log10)
  fold_skew   Bowley skew of the folded profile (heartbeats and self-lensing pulses are bright spikes)
  res_amp     log10 of the 1-99 percentile range of the residual (flux minus the periodic model) over s
  res_skew    Bowley skew of the residual
  n_dip       number of residual dips deeper than 5 s lasting at least 3 cadences (after a 3-day median filter)
  dip_max     deepest such dip / s (log10)
  dip_cv      scatter of the dip depths / their mean (changing depths: dust, comets)
  dip_aper    1 if the dips (>= 3) fit no common period, else 0
  dip_dur     longest dip, days
  n_brt, brt_max, brt_dur   the same for brightenings (flares, lensing pulses, outbursts)
  slow_brt    largest 1-day-binned rise above its quarter's median, over the 1-day noise (log10): slow
              brightening that lasts days to weeks (supernovae, outbursts)
  nonstat     scatter of the per-quarter variability over its median (variability that comes and goes)
  season      largest / smallest per-season (quarter mod 4) variability: high means the variability depends on
              which CCD the star is on - an instrument sign. Used as a glitch flag, not as a feature.
Plus bookkeeping: n_good, frac_rb (rolling-band fraction of the event cadences), and the five strongest
dip/brightening events (time, depth in s, duration) for review.

Usage: weird_features.py --cache DIR --out features.csv [--workers 4] [--kics ...]
"""
import argparse, glob, json, math, os, sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

HARD = 1 | 2 | 4 | 8 | 32 | 128 | 2048 | 8192 | 16384 | 32768
RB = 65536 | 131072
CAD = 0.0204336  # days per long cadence


def bowley(x):
    p5, p50, p95 = np.percentile(x, [5, 50, 95])
    return (p95 + p5 - 2 * p50) / (p95 - p5) if p95 > p5 else 0.0


def noise(f):
    d = np.diff(f)
    return 1.4826 * np.median(np.abs(d - np.median(d))) / math.sqrt(2) if len(d) > 10 else np.nan


def clean(z):
    t, f, q, qu = z['time'], z['pdc'].astype(float), z['qual'], z['quarter']
    ok = np.isfinite(t) & np.isfinite(f) & ((q & HARD) == 0)
    t, f, q, qu = t[ok], f[ok], q[ok], qu[ok]
    # per-quarter normalisation
    for k in np.unique(qu):
        m = qu == k
        med = np.median(f[m])
        f[m] = f[m] / med - 1.0 if med > 0 else np.nan
    ok = np.isfinite(f)
    t, f, q, qu = t[ok], f[ok], q[ok], qu[ok]
    # thermal settling after gaps
    gap_end = np.r_[0, np.where(np.diff(t) > 0.5)[0] + 1]
    keep = np.ones(len(t), bool)
    for i in gap_end:
        keep[(t >= t[i]) & (t < t[i] + 0.5)] = False
    t, f, q, qu = t[keep], f[keep], q[keep], qu[keep]
    # lone single-cadence outliers
    s = noise(f)
    if len(f) > 3 and s > 0:
        nb = np.median(np.vstack([np.r_[f[0], f[:-1]], np.r_[f[1:], f[-1]]]), axis=0)
        lone = (np.abs(f - nb) > 6 * s) & (np.abs(np.r_[f[0], f[:-1]] - nb) < 3 * s) & (np.abs(np.r_[f[1:], f[-1]] - nb) < 3 * s)
        t, f, q, qu = t[~lone], f[~lone], q[~lone], qu[~lone]
    return t, f, q, qu


def running_median(t, f, width):
    """Median of f in a window of `width` days around each point: medians of 0.25-d bins, then a running
    median of those bin medians, interpolated back to the cadences."""
    if len(t) < 10:
        return np.zeros_like(f)
    from scipy.ndimage import median_filter
    idx = np.floor((t - t[0]) / 0.25).astype(int)
    nb = idx[-1] + 1
    o = np.argsort(idx, kind='stable')
    bounds = np.searchsorted(idx[o], np.arange(nb + 1))
    fs = f[o]
    bm = np.full(nb, np.nan)
    for i in np.where(np.diff(bounds) > 0)[0]:
        bm[i] = np.median(fs[bounds[i]:bounds[i + 1]])
    good = np.isfinite(bm)
    centres = t[0] + (np.arange(nb) + 0.5) * 0.25
    # running median over the filled bins only (gaps are skipped, not treated as zeros)
    k = max(1, int(round(width / 0.25)) | 1)
    smooth = median_filter(bm[good], size=k, mode='nearest')
    return np.interp(t, centres[good], smooth)


def periodic_model(t, f):
    from astropy.timeseries import LombScargle
    # 2-hour bins for the periodogram (speed)
    b = np.floor((t - t[0]) / (4 * CAD)).astype(int)
    cnt = np.bincount(b)
    m = cnt > 0
    tb = (np.bincount(b, t) [m] / cnt[m])
    fb = (np.bincount(b, f)[m] / cnt[m])
    df = 1.0 / (4 * (tb[-1] - tb[0]))
    freq = np.arange(1 / 40.0, 24.0, df)
    pw = LombScargle(tb, fb).power(freq, method='fast')
    best = None
    var = np.var(f)
    for fr in freq[np.argsort(pw)[-3:]]:
        for mult in (1, 2):
            P = mult / fr
            ph = ((t - t[0]) / P) % 1.0
            nbin = 200 if P > 2 else 100
            k = np.minimum((ph * nbin).astype(int), nbin - 1)
            c = np.bincount(k, minlength=nbin)
            prof = np.bincount(k, f, minlength=nbin) / np.maximum(c, 1)
            # median-ish robustness: use the mean but require coverage
            if (c == 0).mean() > 0.2:
                continue
            res = f - prof[k]
            frac = 1 - np.var(res) / var if var > 0 else 0.0
            if best is None or frac > best[0] + 0.02:
                best = (frac, P, prof, res)
    if best is None:
        return 0.0, np.nan, 0.0, f.copy()
    frac, P, prof, res = best
    return float(frac), float(P), float(bowley(prof)), res


def events(t, r, s, q, sign, thr=5.0, minlen=3):
    """Runs of consecutive cadences with sign*r > thr*s (allowing single-cadence gaps)."""
    x = sign * r > thr * s
    out = []
    i, n = 0, len(x)
    while i < n:
        if not x[i]:
            i += 1
            continue
        j = i
        while j + 1 < n and (x[j + 1] or (j + 2 < n and x[j + 2] and t[j + 2] - t[j] < 3.5 * CAD)) and t[j + 1] - t[j] < 3.5 * CAD:
            j += 1
        if j - i + 1 >= minlen:
            seg = slice(i, j + 1)
            depth = float(np.max(sign * r[seg]) / s)
            rb = float(np.mean((q[seg] & RB) != 0))
            out.append((float(np.mean(t[seg])), depth, float(t[j] - t[i] + CAD), rb))
        i = j + 1
    # merge events closer than 0.5 d (one event broken by noise)
    merged = []
    for e in sorted(out):
        if merged and e[0] - merged[-1][0] < 0.5:
            a = merged[-1]
            merged[-1] = ((a[0] + e[0]) / 2, max(a[1], e[1]), a[2] + e[2], max(a[3], e[3]))
        else:
            merged.append(e)
    return merged


def fits_period(times, tol=0.3):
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


def features(path):
    kic = int(os.path.basename(path).split('.')[0])
    z = np.load(path)
    t, f, q, qu = clean(z)
    row = {'kic': kic, 'n_good': len(t)}
    if len(t) < 2000:
        row['status'] = 'short'
        return row
    s = noise(f)
    p1, p99 = np.percentile(f, [1, 99])
    p05, p16, p84, p995 = np.percentile(f, [0.5, 16, 84, 99.5])
    row.update(noise_ppm=s * 1e6, amp=math.log10(max(p99 - p1, 1e-7) * 1e6), amp_snr=math.log10(max((p99 - p1) / s, 1e-3)),
               skew=bowley(f), tail=(p995 - p05) / max(p84 - p16, 1e-9),
               vn=float(np.mean(np.diff(f) ** 2) / max(np.var(f), 1e-20)))
    frac, P, fskew, res = periodic_model(t, f)
    row.update(per_frac=frac, per_p=math.log10(P) if np.isfinite(P) else 0.0, fold_skew=fskew)
    r1, r99 = np.percentile(res, [1, 99])
    row.update(res_amp=math.log10(max((r99 - r1) / s, 1e-3)), res_skew=bowley(res))
    # events on the residual after a 3-day running median (keeps dips up to ~1.5 d intact)
    rr = res - running_median(t, res, 3.0)
    # event threshold: the larger of the white noise and the star's own residual scatter, so ordinary
    # spot or pulsation leftovers do not count as events
    sr = max(noise(rr), 1.4826 * float(np.median(np.abs(rr - np.median(rr)))))
    dips = events(t, rr, sr, q, -1)
    brts = events(t, rr, sr, q, +1)
    for nm, ev in (('dip', dips), ('brt', brts)):
        row[f'n_{nm}'] = len(ev)
        row[f'{nm}_max'] = math.log10(max([e[1] for e in ev], default=1.0))
        row[f'{nm}_dur'] = max([e[2] for e in ev], default=0.0)
        d = np.array([e[1] for e in ev])
        row[f'{nm}_cv'] = float(d.std() / d.mean()) if len(d) >= 3 else 0.0
        row[f'{nm}_aper'] = int(len(ev) >= 3 and not fits_period([e[0] for e in ev]))
        top = sorted(ev, key=lambda e: -e[1])[:5]
        row[f'{nm}_top'] = ';'.join(f'{e[0]:.2f}:{e[1]:.1f}:{e[2]:.2f}:{e[3]:.2f}' for e in top)
        row[f'{nm}_rb'] = float(np.mean([e[3] for e in top])) if top else 0.0
    # slow brightening: 1-day bins vs quarter median
    sb = 0.0
    for k in np.unique(qu):
        m = qu == k
        if m.sum() < 200:
            continue
        b = np.floor((t[m] - t[m][0])).astype(int)
        c = np.bincount(b)
        mb = np.bincount(b, f[m])[c > 20] / c[c > 20]
        if len(mb) < 10:
            continue
        sd = 1.4826 * np.median(np.abs(np.diff(mb))) / math.sqrt(2)
        if sd > 0:
            sb = max(sb, (np.max(mb) - np.median(mb)) / sd)
    row['slow_brt'] = math.log10(max(sb, 1.0))
    # non-stationarity and season dependence of the residual variability
    qamp, seas = [], {}
    for k in np.unique(qu):
        m = qu == k
        if m.sum() < 500:
            continue
        a = np.subtract(*np.percentile(res[m], [95, 5]))
        qamp.append(a)
        seas.setdefault(int(k) % 4, []).append(a)
    qamp = np.array(qamp)
    # PDC ramp check: the straight-line change across each quarter, largest over the median of all quarters.
    # One quarter with a big ramp and the others flat is the usual sign of a cotrending failure.
    ramps = []
    for k in np.unique(qu):
        m = qu == k
        if m.sum() < 500:
            continue
        cf = np.polyfit(t[m] - t[m].mean(), f[m], 1)
        ramps.append(abs(cf[0]) * (t[m][-1] - t[m][0]))
    ramps = np.array(ramps)
    row['q_ramp'] = float(ramps.max() / max(np.median(ramps), s / 10)) if len(ramps) >= 4 else 1.0
    row['q_ramp_snr'] = float(ramps.max() / s) if len(ramps) else 0.0
    row['nonstat'] = float(np.std(qamp) / np.median(qamp)) if len(qamp) > 2 and np.median(qamp) > 0 else 0.0
    sm = [np.median(v) for v in seas.values()]
    row['season'] = float(max(sm) / min(sm)) if len(sm) >= 3 and min(sm) > 0 else 1.0
    row['status'] = 'ok'
    return row


def safe(path):
    try:
        return features(path)
    except Exception as e:  # noqa: BLE001
        return {'kic': int(os.path.basename(path).split('.')[0]), 'status': f'error:{type(e).__name__}:{e}'[:120]}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--cache', required=True); ap.add_argument('--out', required=True)
    ap.add_argument('--workers', type=int, default=4); ap.add_argument('--kics', default='')
    a = ap.parse_args()
    paths = sorted(glob.glob(os.path.join(a.cache, '*.npz')))
    paths = [p for p in paths if not p.endswith('.tmp.npz')]
    if a.kics:
        want = {x.strip() for x in a.kics.split(',')}
        paths = [p for p in paths if os.path.basename(p).split('.')[0] in want]
    import csv
    rows = []
    with ProcessPoolExecutor(a.workers) as ex:
        for i, r in enumerate(ex.map(safe, paths, chunksize=4)):
            rows.append(r)
            if (i + 1) % 200 == 0:
                print(f'{i + 1}/{len(paths)}', file=sys.stderr, flush=True)
    keys = []
    for r in rows:
        for k in r:
            if k not in keys:
                keys.append(k)
    with open(a.out, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)
    print(f'{len(rows)} stars, ok {sum(r.get("status") == "ok" for r in rows)}', file=sys.stderr)


if __name__ == '__main__':
    sys.exit(main())
