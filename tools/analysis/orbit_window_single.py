#!/usr/bin/env python3
"""Single-transit search inside windows predicted from an astrometric (Gaia NSS) orbit.

For each star: the two conjunctions of the companion (true anomaly 90 deg - omega and 270 deg - omega;
astrometry alone leaves omega ambiguous by 180 deg, so either one can be the transit) are propagated
into the Kepler window, with a crude 1-sigma width from the periastron-time, period and omega errors.
The PDCSAP light curve (quality 0) is detrended per quarter with a running median (3 d window, so a
transit of up to ~1 d survives), then a box search over durations 4-48 h gives the deepest dips.
Each dip's depth/sigma is calibrated against the same search on the flipped light curve (2 - flux),
which has the same noise but no real dips. Output: one line per dip with the conjunction it falls
in (if any) and the flipped-curve false-alarm comparison.

Usage: orbit_window_single.py ORBITS.csv --cache DIR [--top 5]
ORBITS.csv columns: kic,period,period_error,t_periastron_bkjd,t_periastron_error,eccentricity,
arg_periastron,arg_periastron_error,m1,m2,rstar
"""
import argparse, csv, math, os, sys
import numpy as np
from scipy.ndimage import median_filter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vet_events import fetch  # noqa: E402
from astropy.io import fits  # noqa: E402

DURS_H = (4, 6, 9, 13, 18, 24, 32, 48)
CAD_D = 0.0204336


def conjunctions(o, t_lo=100.0, t_hi=1620.0):
    P, e, w = o['period'], o['eccentricity'], o['arg_periastron']
    out = []
    for lab, nu_deg in (('A', 90.0 - w), ('B', 270.0 - w)):
        nu = math.radians(nu_deg)
        E = 2 * math.atan2(math.sqrt(1 - e) * math.sin(nu / 2), math.sqrt(1 + e) * math.cos(nu / 2))
        M = E - e * math.sin(E)
        t0 = o['t_periastron_bkjd'] + M / (2 * math.pi) * P
        n = math.floor((t_lo - t0) / P)    # first cycle at or before t_lo; walk forward to t_hi (any period)
        while True:
            t = t0 + n * P
            if t >= t_hi:
                break
            if t > t_lo:
                sig = math.sqrt(o['t_periastron_error'] ** 2 + (n * o['period_error']) ** 2
                                + (o['arg_periastron_error'] / 360.0 * P) ** 2)
                out.append((lab, t, sig))
            n += 1
    return out


def expected(o):
    """Transit duration (h, central) and depth for a 1 R_Jup body; a in AU from Kepler's law."""
    a_au = ((o['m1'] + o['m2']) * (o['period'] / 365.25) ** 2) ** (1 / 3)
    rs = o['rstar']
    dur_h = o['period'] * 24 / math.pi * math.asin(min(1.0, rs * 0.00465 / a_au)) * math.sqrt(1 - o['eccentricity'] ** 2)
    depth = (0.10045 / rs) ** 2
    return dur_h, depth, rs * 0.00465 / a_au


def load(files):
    t, f = [], []
    for fn in files:
        with fits.open(fn) as h:
            d = h[1].data
            m = np.isfinite(d['PDCSAP_FLUX']) & np.isfinite(d['TIME']) & (d['SAP_QUALITY'] == 0)
            tt = np.asarray(d['TIME'][m], float); ff = np.asarray(d['PDCSAP_FLUX'][m], float)
        if ff.size < 200:
            continue
        ff = ff / median_filter(ff, size=int(3.0 / CAD_D) | 1, mode='nearest')
        t.append(tt); f.append(ff)
    t = np.concatenate(t); f = np.concatenate(f); o = np.argsort(t)
    return t[o], f[o]


def box_search(t, f):
    """Deepest box dips: for each duration, the running mean on a fixed grid; depth/sigma with a robust sigma."""
    sig = 1.4826 * np.median(np.abs(f - np.median(f)))
    res = []
    for dh in DURS_H:
        w = dh / 24.0
        grid = np.arange(t[0], t[-1], w / 4)
        lo = np.searchsorted(t, grid - w / 2); hi = np.searchsorted(t, grid + w / 2)
        cs = np.concatenate([[0.0], np.cumsum(1 - f)])
        n = hi - lo
        ok = n >= 0.6 * w / CAD_D
        dep = np.where(ok, (cs[hi] - cs[lo]) / np.maximum(n, 1), np.nan)
        snr = dep / sig * np.sqrt(np.maximum(n, 1))
        for i in np.where(ok)[0]:
            res.append((snr[i], grid[i], dh, dep[i], n[i]))
    res.sort(key=lambda r: -r[0])
    picked = []
    for r in res:
        if all(abs(r[1] - p[1]) > 1.0 for p in picked):
            picked.append(r)
        if len(picked) >= 50:
            break
    return picked, sig


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('orbits'); ap.add_argument('--cache', default='lc_cache'); ap.add_argument('--top', type=int, default=5)
    a = ap.parse_args()
    for row in csv.DictReader(open(a.orbits)):
        o = {k: float(v) for k, v in row.items() if k != 'kic'}
        kic = int(row['kic'])
        files = fetch(kic, a.cache)
        if not files:
            print(f'{kic} no light curve'); continue
        t, f = load(files)
        dur_h, depth, ra = expected(o)
        conj = conjunctions(o)
        dips, sig = box_search(t, f)
        flip, _ = box_search(t, 2 - f)
        fa = flip[0][0] if flip else float('nan')
        cov = sum(1 for _ in t) * CAD_D
        print(f'{kic} N={t.size} span {t[0]:.0f}-{t[-1]:.0f} rms {sig*1e6:.0f} ppm; expected central transit {dur_h:.1f} h, '
              f'depth {depth*1e6:.0f} ppm for 1 RJ, geometric P(transit) {ra*100:.2f}%; best flipped-curve dip snr {fa:.1f}')
        for lab, tc, s in conj:
            inwin = (t > tc - s) & (t < tc + s)
            print(f'   conj{lab} {tc:.0f}+/-{s:.0f}: Kepler covers {inwin.sum()*CAD_D:.0f} of {2*s:.0f} d')
        for snr, tm, dh, dep, n in dips[:a.top]:
            inc = [f'conj{lab}' for lab, tc, s in conj if abs(tm - tc) < s]
            print(f'   dip t={tm:.2f} dur {dh} h depth {dep*1e6:.0f} ppm snr {snr:.1f} {"in "+",".join(inc) if inc else ""}')
        # sensitivity: the shallowest box at the expected duration that would beat the flipped maximum
        n_exp = max(1, dur_h / 24 / CAD_D)
        print(f'   detectable depth at {dur_h:.0f} h (beats flipped max): {fa*sig/math.sqrt(n_exp)*1e6:.0f} ppm')


if __name__ == '__main__':
    main()
