#!/usr/bin/env python3
"""ZTF / ASAS-SN pilot: check Kepler-field odd signals against ground-based light curves.

Input: DATA (output of ground_fetch.py: ztf/<kic>.csv, asassn/<kic>.csv), the target list, and optionally a
cache of Kepler light curves (weird_fetch.py npz files) for the single-dip period test.

Per star it reports, for each survey: usable points, time span, median magnitude, robust scatter per point,
and the deepest/brightest outliers grouped into events; a box search (controls and repeating dips); a
Lomb-Scargle search; and, for single Kepler dips, which orbital periods the Kepler + ground data rule out.

Times are converted to BKJD (BJD - 2454833) from the survey's heliocentric JD (differences of a minute or
two do not matter at these durations).

Usage: ground_check.py --data DIR --targets CSV [--kepler-cache DIR] --out DIR
"""
import argparse, csv, json, os, sys

import numpy as np
import pandas as pd

BK = 2454833.0
# single Kepler dips to test (from the comet-run vetting, Dec 17): t0 BKJD, depth (fraction), full duration (d)
SINGLES = {5125633: (670.387, 0.085, 0.37), 9413755: (1475.6, 0.0093, 0.5)}
# periods to check by folding (known or published values for the controls; our signals for the rest)
KNOWN_P = {10020423: 7.4484, 8572936: 27.796, 9837578: 20.734, 12644769: 41.079,
           8386982: 36.2, 8911885: 3.26, 8647629: 2.5}


def robust_sigma(x):
    x = np.asarray(x, float)
    return 1.4826 * np.median(np.abs(x - np.median(x))) if len(x) else np.nan


def sep_arcsec(ra1, dec1, ra2, dec2):
    d = np.radians
    c = np.sin(d(dec1)) * np.sin(d(dec2)) + np.cos(d(dec1)) * np.cos(d(dec2)) * np.cos(d(ra1 - ra2))
    return np.degrees(np.arccos(np.clip(c, -1, 1))) * 3600


def load_ztf(path, ra, dec, max_sep=1.5, min_n=20):
    """ZTF PSF photometry: catflags == 0, one series per object id (field, CCD quadrant, band) whose median
    position is within max_sep arcsec of the target. Returns (frame, notes)."""
    notes = []
    if not os.path.exists(path):
        return None, ['no file']
    try:
        z = pd.read_csv(path)
    except Exception as e:
        return None, [f'unreadable: {e}']
    if len(z) == 0:
        return None, ['no points']
    z = z[(z.catflags == 0) & np.isfinite(z.mag) & np.isfinite(z.magerr) & (z.magerr < 0.25)]
    out = []
    for oid, g in z.groupby('oid'):
        s = sep_arcsec(ra, dec, np.median(g.ra), np.median(g.dec))
        if s > max_sep:
            notes.append(f'oid {oid} skipped: {s:.1f}" from target')
            continue
        if len(g) < min_n:
            continue
        m0 = np.median(g.mag)
        f = 10 ** (-0.4 * (g.mag.values - m0))
        e = 0.4 * np.log(10) * g.magerr.values * f
        out.append(pd.DataFrame({'t': g.hjd.values - BK, 'f': f, 'e': e, 'mag': g.mag.values,
                                 'band': 'ZTF-' + g.filtercode.str[-1].values, 'series': f'ztf{oid}'}))
    if not out:
        return None, notes + ['no usable series']
    return pd.concat(out, ignore_index=True), notes


def _asassn_pick(a, path, ra, dec):
    """Choose one ASAS-SN source when the cone holds several: the one nearest (ra, dec) when positions are
    known (from the light-curve columns or the <kic>_index.csv / <row>_cat.csv catalog file saved beside it),
    else the one with the most points. The old rule (most points) picks a brighter neighbour, which has more
    good-quality epochs, over a faint target."""
    pos = None
    a = a.assign(asas_sn_id=a.asas_sn_id.astype(str))
    if {'ra_deg', 'dec_deg'} <= set(a.columns):
        pos = a.groupby('asas_sn_id')[['ra_deg', 'dec_deg']].first()
    else:
        stem = path[:-7] if path.endswith('.csv.gz') else path[:-4] if path.endswith('.csv') else path
        for side in (stem + '_index.csv', stem + '_cat.csv'):
            if os.path.exists(side):
                c = pd.read_csv(side)
                if {'asas_sn_id', 'ra_deg', 'dec_deg'} <= set(c.columns):
                    c = c.assign(asas_sn_id=c.asas_sn_id.astype(str))
                    pos = c.drop_duplicates('asas_sn_id').set_index('asas_sn_id')[['ra_deg', 'dec_deg']]
                    break
    counts = a.asas_sn_id.value_counts()
    if pos is not None and ra is not None and dec is not None:
        pos = pos[pos.index.isin(counts.index)].dropna()
        if len(pos):
            dra = ((pos.ra_deg - ra + 180.0) % 360.0) - 180.0
            d = np.hypot(dra * np.cos(np.radians(dec)), pos.dec_deg - dec) * 3600
            best = d.idxmin()
            return best, f'{len(counts)} sources in cone; kept nearest {best} ({d[best]:.1f} arcsec, {counts[best]} points)'
    return counts.index[0], f'{len(counts)} sources in cone; kept {counts.index[0]} ({counts.iloc[0]} points; no positions, most points)'


def load_asassn(path, min_n=20, ra=None, dec=None):
    """ASAS-SN Sky Patrol v2: quality G, finite magnitude errors; one series per (source id, camera, filter).
    When the cone holds more than one source, the one nearest the target is kept (see _asassn_pick)."""
    if not os.path.exists(path):
        return None, ['no file']
    a = pd.read_csv(path)
    notes = []
    if len(a) == 0:
        return None, ['no points']
    if 'asas_sn_id' in a.columns and a.asas_sn_id.nunique() > 1:
        best, why = _asassn_pick(a, path, ra, dec)
        notes.append(why)
        a = a[a.asas_sn_id.astype(str) == str(best)]
    q = a['quality'].astype(str).str.upper() == 'G' if 'quality' in a.columns else np.ones(len(a), bool)
    a = a[q & np.isfinite(a.mag_err) & (a.mag_err > 0) & (a.mag_err < 0.25) & (a.mag < 30)]
    out = []
    keys = [k for k in ('camera', 'phot_filter') if k in a.columns]
    for key, g in a.groupby(keys) if keys else [('all', a)]:
        if len(g) < min_n:
            continue
        m0 = np.median(g.mag)
        f = 10 ** (-0.4 * (g.mag.values - m0))
        e = 0.4 * np.log(10) * g.mag_err.values * f
        filt = str(g.phot_filter.iloc[0]) if 'phot_filter' in g.columns else '?'
        out.append(pd.DataFrame({'t': g.jd.values - BK, 'f': f, 'e': e, 'mag': g.mag.values,
                                 'band': 'ASASSN-' + filt, 'series': f'asassn{key}'}))
    if not out:
        return None, notes + ['no usable series']
    return pd.concat(out, ignore_index=True), notes


def detrend(df, win=30.0):
    """Divide each series by a running median over +-win/2 days (keeps events shorter than a few days)."""
    df = df.sort_values('t').copy()
    for s, g in df.groupby('series'):
        t, f = g.t.values, g.f.values
        base = np.array([np.median(f[np.abs(t - ti) < win / 2]) for ti in t])
        df.loc[g.index, 'f'] = f / base
        df.loc[g.index, 'e'] = g.e.values / base
    return df


def add_sigma(df):
    """Per-series robust scatter, floored at the reported error: z = (f - 1) / sigma."""
    df = df.copy()
    sig = np.empty(len(df))
    for s, g in df.groupby('series'):
        rs = robust_sigma(g.f.values)
        sig[df.index.get_indexer(g.index)] = np.maximum(rs, g.e.values)
    df['sig'] = sig
    df['z'] = (df.f - 1) / df.sig
    return df


def events(df, sign=-1, zmin=5.0, gap=1.0):
    """Points beyond zmin sigma (dips for sign -1, brightenings for +1), grouped into events of points closer
    than gap days. Each event: start, end, n points, n series, deepest change, max |z|."""
    x = df[sign * df.z >= zmin].sort_values('t')
    ev, cur = [], []
    for _, r in x.iterrows():
        if cur and r.t - cur[-1].t > gap:
            ev.append(cur); cur = []
        cur.append(r)
    if cur:
        ev.append(cur)
    out = []
    for e in ev:
        out.append({'t0': round(e[0].t, 3), 't1': round(e[-1].t, 3), 'n': len(e),
                    'n_series': len({r.series for r in e}), 'bands': ','.join(sorted({r.band for r in e})),
                    'change_pct': round(100 * (min(r.f for r in e) - 1 if sign < 0 else max(r.f for r in e) - 1), 2),
                    'max_z': round(max(sign * r.z for r in e), 1)})
    return out


def bls(df, pmin=0.5, pmax=60.0):
    from astropy.timeseries import BoxLeastSquares
    t, f, e = df.t.values, df.f.values, df.sig.values
    m = BoxLeastSquares(t, f, dy=e)
    periods = np.exp(np.linspace(np.log(pmin), np.log(pmax), 60000))
    r = m.power(periods, [0.05, 0.1, 0.2, 0.3], objective='snr')
    order = np.argsort(r.power)[::-1]
    top, used = [], []
    for i in order:
        p = r.period[i]
        if any(abs(p / u - 1) < 0.002 for u in used):
            continue
        used.append(p)
        top.append({'period': round(float(p), 5), 'snr': round(float(r.power[i]), 1),
                    'depth_pct': round(100 * float(r.depth[i]), 2), 'dur_d': float(r.duration[i])})
        if len(top) == 5:
            break
    return top


def lomb(df, pmin=0.2, pmax=60.0):
    from astropy.timeseries import LombScargle
    out = {}
    for band, g in df.groupby('band'):
        if len(g) < 50:
            continue
        ls = LombScargle(g.t.values, g.f.values, g.sig.values)
        fr = np.linspace(1 / pmax, 1 / pmin, 200000)
        pw = ls.power(fr)
        # ground surveys observe once a night: peaks near 1, 2 and 3 cycles/day
        # (periods ~1 d, 0.5 d, 0.33 d) are mostly the sampling, not the star
        alias = np.zeros(fr.size, bool)
        for k in (1, 2, 3):
            alias |= np.abs(fr - k) < 0.02
        pw = np.where(alias, 0.0, pw)
        i = np.argsort(pw)[::-1]
        top, used = [], []
        for j in i:
            p = 1 / fr[j]
            if any(abs(p / u - 1) < 0.01 for u in used):
                continue
            used.append(p)
            top.append({'period': round(float(p), 4), 'power': round(float(pw[j]), 3),
                        'fap': float(ls.false_alarm_probability(pw[j]))})
            if len(top) == 3:
                break
        out[band] = top
    return out


def fold_amp(df, period):
    """Semi-amplitude (percent) of a sinusoid at period, per band, with its error."""
    out = {}
    for band, g in df.groupby('band'):
        if len(g) < 30:
            continue
        ph = 2 * np.pi * g.t.values / period
        A = np.vstack([np.ones_like(ph), np.sin(ph), np.cos(ph)]).T
        w = 1 / g.sig.values
        c, *_ = np.linalg.lstsq(A * w[:, None], g.f.values * w, rcond=None)
        cov = np.linalg.inv((A * w[:, None]).T @ (A * w[:, None]))
        amp = np.hypot(c[1], c[2])
        err = np.sqrt((c[1] ** 2 * cov[1, 1] + c[2] ** 2 * cov[2, 2]) / max(amp ** 2, 1e-30))
        out[band] = {'amp_pct': round(100 * amp, 3), 'err_pct': round(100 * err, 3), 'n': int(len(g))}
    return out


def kepler_series(cache, kic):
    p = os.path.join(cache, f'{kic}.npz')
    if not cache or not os.path.exists(p):
        return None
    d = np.load(p)
    bad = 1 | 2 | 4 | 8 | 32 | 128 | 1024 | 2048 | 4096 | 16384
    ok = np.isfinite(d['time']) & np.isfinite(d['pdc']) & ((d['qual'] & bad) == 0)
    t, f = d['time'][ok], d['pdc'][ok].astype(float)
    q = d['quarter'][ok]
    for qq in np.unique(q):
        m = q == qq
        f[m] /= np.median(f[m])
    return t, f


def period_test(kepler, ground, t0, depth, dur, pmin=1.0, pmax=6000.0, binw=0.01):
    """For a single eclipse at t0 (BKJD) with depth and full duration dur, test every orbital period on a grid.

    A period is ruled out by a data set when at least two of its points fall in the central half (+-dur/4) of
    one predicted eclipse and are more than 3 sigma above 1 - depth/2 (half the observed depth, so a V-shaped
    grazing eclipse still counts there). It is supported when at least two points in the central half of one
    predicted eclipse are more than 3 sigma below 1 - depth/2. Kepler points within one duration of t0 (the dip
    itself) are ignored. Points are counted on a 0.01-day time grid with cumulative sums, so every predicted
    eclipse costs one lookup.
    Returns dict of arrays: period, <set>_out, <set>_support, <set>_cover (two or more points in the window)."""
    half = dur / 4.0
    level = 1 - depth / 2
    sets = {}
    if kepler is not None:
        kt, kf = kepler
        ks = robust_sigma(np.diff(kf)) / np.sqrt(2)
        m = np.abs(kt - t0) > dur
        sets['kepler'] = (kt[m], kf[m], np.full(m.sum(), ks))
    if ground is not None and len(ground):
        sets['ground'] = (ground.t.values, ground.f.values, ground.sig.values)
    tmin = min(x[0].min() for x in sets.values()) - 1
    tmax = max(x[0].max() for x in sets.values()) + 1
    base = max(tmax - t0, t0 - tmin)
    ps, p = [], pmin
    while p < pmax:
        ps.append(p)
        p += 0.5 * half * p / base
    ps = np.array(ps)
    nb = int((tmax - tmin) / binw) + 2
    hb = int(half / binw)
    res = {'period': ps}
    for name, (t, f, sg) in sets.items():
        idx = ((t - tmin) / binw).astype(int)
        cums = {}
        for key, sel in (('all', np.ones(len(t), bool)), ('above', (f - level) / sg > 3), ('below', (level - f) / sg > 3)):
            c = np.bincount(idx[sel], minlength=nb).astype(np.int32)
            cums[key] = np.concatenate([[0], np.cumsum(c)])
        out = np.zeros(len(ps), bool); sup = np.zeros(len(ps), bool); cov = np.zeros(len(ps), bool)
        for i, P in enumerate(ps):
            n = np.arange(np.ceil((tmin - t0) / P), np.floor((tmax - t0) / P) + 1)
            n = n[n != 0]
            if len(n) == 0:
                continue
            c = ((t0 + n * P - tmin) / binw).astype(int)
            lo = np.clip(c - hb, 0, nb); hi = np.clip(c + hb + 1, 0, nb)
            cnt = lambda k: cums[k][hi] - cums[k][lo]
            cov[i] = (cnt('all') >= 2).any()
            out[i] = (cnt('above') >= 2).any()
            sup[i] = (cnt('below') >= 2).any()
        res[f'{name}_out'] = out; res[f'{name}_support'] = sup; res[f'{name}_cover'] = cov
    return res


def summarize_periods(res, edges=(1, 10, 100, 300, 1000, 2000, 3000, 6000)):
    ps = res['period']
    kout = res.get('kepler_out', np.zeros(len(ps), bool))
    gout = res.get('ground_out', np.zeros(len(ps), bool))
    gsup = res.get('ground_support', np.zeros(len(ps), bool))
    rows = []
    for a, b in zip(edges[:-1], edges[1:]):
        m = (ps >= a) & (ps < b)
        if not m.any():
            continue
        # fraction of the range in log period (grid is not uniform in log P; weight by dlogP)
        w = np.gradient(np.log(ps))[m]
        frac = lambda x: round(float((w * x[m]).sum() / w.sum()), 3)
        rows.append({'range_d': f'{a}-{b}', 'kepler_rules_out': frac(kout), 'ground_rules_out': frac(gout & ~kout),
                     'still_allowed': frac(~kout & ~gout), 'ground_supports': frac(gsup & ~kout & ~gout)})
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--data', required=True)
    ap.add_argument('--targets', required=True)
    ap.add_argument('--kepler-cache', default='')
    ap.add_argument('--out', required=True)
    ap.add_argument('--only', default='')
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    only = {int(x) for x in a.only.split(',') if x}
    report = {}
    for r in csv.DictReader(open(a.targets)):
        kic, ra, dec = int(r['kic']), float(r['ra']), float(r['dec'])
        if only and kic not in only:
            continue
        rep = {'role': r['role'], 'note': r['note']}
        z, zn = load_ztf(f'{a.data}/ztf/{kic}.csv', ra, dec)
        s, sn = load_asassn(f'{a.data}/asassn/{kic}.csv', ra=ra, dec=dec)
        rep['notes'] = {'ztf': zn[:6], 'asassn': sn[:6]}
        frames = {}
        for name, df in (('ztf', z), ('asassn', s)):
            if df is None:
                continue
            raw = add_sigma(df.reset_index(drop=True))
            frames[name] = raw
            per = []
            for band, g in raw.groupby('band'):
                per.append({'band': band, 'n': int(len(g)), 'series': int(g.series.nunique()),
                            'span': f'{g.t.min() + BK - 2400000.5:.0f}-{g.t.max() + BK - 2400000.5:.0f} MJD',
                            'median_mag': round(float(np.median(g.mag)), 2),
                            'scatter_pct': round(100 * robust_sigma(g.f.values), 2),
                            'median_err_pct': round(100 * float(np.median(g.e.values)), 2)})
            rep[name] = {'bands': per}
            dt = add_sigma(detrend(df.reset_index(drop=True)).reset_index(drop=True))
            frames[name + '_dt'] = dt
            rep[name]['dips'] = sorted(events(dt, -1), key=lambda e: -e['max_z'])[:8]
            rep[name]['brightenings'] = sorted(events(dt, +1), key=lambda e: -e['max_z'])[:8]
        both = [frames[k] for k in ('ztf_dt', 'asassn_dt') if k in frames]
        if both:
            allg = pd.concat(both, ignore_index=True)
            if r['role'] == 'control' or kic in (8508736,):
                rep['bls'] = bls(allg)
            rawall = pd.concat([frames[k] for k in ('ztf', 'asassn') if k in frames], ignore_index=True)
            rep['lomb'] = lomb(rawall)
            if kic in KNOWN_P:
                rep['amp_at_period'] = {'period': KNOWN_P[kic], 'ground': fold_amp(rawall, KNOWN_P[kic])}
                k = kepler_series(a.kepler_cache, kic)
                if k is not None:
                    kd = pd.DataFrame({'t': k[0], 'f': k[1], 'sig': robust_sigma(np.diff(k[1])) / np.sqrt(2),
                                       'band': 'Kepler'})
                    rep['amp_at_period']['kepler'] = fold_amp(kd, KNOWN_P[kic])
            if kic in SINGLES:
                t0, depth, dur = SINGLES[kic]
                # detrended ground data (30-day running median; the eclipse lasts hours)
                res = period_test(kepler_series(a.kepler_cache, kic), allg, t0, depth, dur)
                rep['period_test'] = summarize_periods(res)
                gs = res.get('ground_support', np.zeros(0, bool)) & ~res.get('kepler_out', 0) & ~res.get('ground_out', 0)
                rep['period_test_supported_periods'] = [round(float(p), 4) for p in res['period'][gs][:50]]
                np.savez_compressed(f'{a.out}/period_test_{kic}.npz', **res)
            for k2, df in frames.items():
                df.to_csv(f'{a.out}/{kic}_{k2}.csv.gz', index=False)
        report[kic] = rep
        print(kic, json.dumps(rep, default=str)[:3000], flush=True)
    json.dump(report, open(f'{a.out}/report.json', 'w'), indent=1, default=str)


if __name__ == '__main__':
    sys.exit(main())
