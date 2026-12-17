#!/usr/bin/env python3
"""Look for another transit of a Kepler single-transit candidate in TESS full-frame images.

Usage: python3 tools/analysis/tess_single.py KIC DEPTH_PPM DURATION_H [--radec RA,DEC] [--out DIR]
                                             [--size 11] [--cache DIR]
TESS has observed the Kepler field in many sectors since 2019. For each sector that covers the star
(TESScut), this makes simple aperture photometry from an FFI cutout (aperture: pixels within 1.5 px of the
star; background: median of pixels beyond 4 px; quality 0 only), and slides a box of the candidate's duration over the
light curve, measuring each box against a straight-line baseline fitted to the day on either side. It reports:
  - per sector: cadence, the noise of one duration-long box (ppm), the expected SNR of the candidate's
    depth, and the fraction of injected copies of the candidate (box of DEPTH_PPM, DURATION_H at random
    times) recovered at SNR >= 7: can TESS see this transit at all?
  - the deepest box dips found (time, depth, SNR) for a person to look at; a real second transit would be a
    dip near DEPTH_PPM at SNR >= 7 that is not at a sector or orbit edge.
TESS pixels are 21 arcsec, so the aperture includes neighbours: a dip here confirms a period, not the source.
Writes DIR/KIC_tess.json and DIR/KIC_tess.png. RA/Dec default to the Kepler light-curve header.
"""
import argparse, glob, io, json, os, sys, urllib.parse, zipfile
import numpy as np
from astropy.io import fits
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vet_events import fetch, _get  # noqa: E402

TESSCUT = 'https://mast.stsci.edu/tesscut/api/v0.1'
BTJD_TO_MJD = 2457000.0 - 2400000.5


def radec_from_kepler(kic, cache):
    p = fetch(kic, cache)[0]
    h = fits.getheader(p, 0)
    return float(h['RA_OBJ']), float(h['DEC_OBJ'])


def sectors(ra, dec):
    q = urllib.parse.urlencode(dict(ra=ra, dec=dec, radius='0m'))
    return sorted({int(r['sector']) for r in json.loads(_get(f'{TESSCUT}/sector?{q}'))['results']})


def cutout(ra, dec, sector, size, cache):
    p = os.path.join(cache, f'tess_{ra:.5f}_{dec:.5f}_{sector}_{size}.fits')
    if not os.path.exists(p):
        q = urllib.parse.urlencode(dict(ra=ra, dec=dec, x=size, y=size, sector=sector))
        z = zipfile.ZipFile(io.BytesIO(_get(f'{TESSCUT}/astrocut?{q}')))
        names = [n for n in z.namelist() if n.endswith('.fits')]
        if not names:
            raise IOError(f'no cutout for sector {sector}')
        open(p + '.part', 'wb').write(z.read(names[0]))
        os.replace(p + '.part', p)
    return p


def photometry(path):
    with fits.open(path) as h:
        d = h[1].data
        t, f, q = d['TIME'], d['FLUX'].astype(float), d['QUALITY']
    n = f.shape[1]
    yy, xx = np.indices(f.shape[1:])
    c = (n - 1) / 2
    r = np.hypot(xx - c, yy - c)
    ap, bk = r <= 1.5, r > 4
    bkg = np.nanmedian(f[:, bk], axis=1)
    flux = np.nansum(f[:, ap], axis=1) - ap.sum() * bkg
    ok = (q == 0) & np.isfinite(t) & np.isfinite(flux) & (flux > 0)
    t, flux = t[ok], flux[ok]
    return t + BTJD_TO_MJD, flux / np.nanmedian(flux)


def local_depth(t, y, tc, dur, base=1.0):
    """depth of a box of length dur at tc against a straight line fitted to the flux from dur/2 + 0.1 d to
    dur/2 + base d on both sides (the box itself never enters the baseline). NaN without both sides."""
    dt = t - tc
    m_in = np.abs(dt) < dur / 2
    m_out = (np.abs(dt) > dur / 2 + 0.1) & (np.abs(dt) < dur / 2 + base)
    if m_in.sum() < 3 or (dt[m_out] < 0).sum() < 5 or (dt[m_out] > 0).sum() < 5:
        return np.nan, int(m_in.sum())
    c = np.polyfit(dt[m_out], y[m_out], 1)
    return float(np.mean(np.polyval(c, dt[m_in]) - y[m_in]) / c[1]), int(m_in.sum())


def box_scan(t, y, dur, step):
    """local box depth on a grid of times; noise = robust scatter of all box depths (includes red noise)."""
    cad = np.median(np.diff(t))
    grid = np.arange(t.min() + dur / 2, t.max() - dur / 2, step)
    dep = np.full(len(grid), np.nan)
    for i, tc in enumerate(grid):
        d, k = local_depth(t, y, tc, dur)
        if k >= 0.7 * dur / cad:
            dep[i] = d
    v = dep[np.isfinite(dep)]
    sig = 1.4826 * np.median(np.abs(v - np.median(v))) if v.size > 20 else np.nan
    return grid, dep, sig


def analyse_sector(t, y, depth, dur, rng, n_inj=200):
    cad = np.median(np.diff(t))
    grid, dep, sig = box_scan(t, y, dur, max(cad, dur / 6))
    # injection: put the candidate at random times and measure its box depth there the same way
    rec, ok = 0, 0
    for _ in range(n_inj):
        tc = rng.uniform(t.min() + dur, t.max() - dur)
        m = np.abs(t - tc) < dur / 2
        if m.sum() < 0.7 * dur / cad:
            continue
        d, _ = local_depth(t, y * np.where(m, 1 - depth, 1.0), tc, dur)
        if not np.isfinite(d):
            continue
        ok += 1
        rec += d / sig >= 7
    res = y / np.median(y) - 1
    return res, grid, dep, sig, (rec / ok if ok else np.nan)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('kic', type=int); ap.add_argument('depth_ppm', type=float); ap.add_argument('dur_h', type=float)
    ap.add_argument('--radec'); ap.add_argument('--out', default='tess'); ap.add_argument('--size', type=int, default=11)
    ap.add_argument('--cache', default='lc_cache')
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True); os.makedirs(a.cache, exist_ok=True)
    ra, dec = map(float, a.radec.split(',')) if a.radec else radec_from_kepler(a.kic, a.cache)
    depth, dur = a.depth_ppm * 1e-6, a.dur_h / 24
    rng = np.random.default_rng(1)
    secs = sectors(ra, dec)
    print(f'KIC {a.kic} RA {ra:.5f} Dec {dec:.5f}: TESS sectors {secs}', flush=True)
    summary, dips, panels = [], [], []
    for s in secs:
        try:
            t, y = photometry(cutout(ra, dec, s, a.size, a.cache))
            if len(t) < 100:
                raise ValueError('too few good cadences')
            res, grid, dep, sig, frac = analyse_sector(t, y, depth, dur, rng)
        except Exception as e:
            summary.append(dict(sector=s, error=str(e)[:120])); print(s, 'error', e, flush=True); continue
        cad_min = round(float(np.median(np.diff(t))) * 1440, 1)
        row = dict(sector=s, n=len(t), cadence_min=cad_min, mjd_range=[round(float(t.min()), 2), round(float(t.max()), 2)],
                   box_noise_ppm=round(sig * 1e6, 1), expected_snr=round(depth / sig, 2), injected_recovered=round(float(frac), 3))
        summary.append(row); print(json.dumps(row), flush=True)
        good = np.isfinite(dep)
        for i in np.argsort(-np.where(good, dep, -np.inf))[:3]:
            if good[i]:
                dips.append(dict(sector=s, mjd=round(float(grid[i]), 3), depth_ppm=round(float(dep[i]) * 1e6, 1),
                                 snr=round(float(dep[i] / sig), 2)))
        panels.append((s, t, res, grid, dep, sig))
    dips.sort(key=lambda d: -d['snr'])
    out = dict(kic=a.kic, ra=ra, dec=dec, depth_ppm=a.depth_ppm, dur_h=a.dur_h, sectors=summary, top_dips=dips[:15])
    json.dump(out, open(os.path.join(a.out, f'{a.kic}_tess.json'), 'w'), indent=1)
    if panels:
        fig, ax = plt.subplots(len(panels), 1, figsize=(12, 1.8 * len(panels) + 0.5), squeeze=False)
        for k, (s, t, res, grid, dep, sig) in enumerate(panels):
            a_ = ax[k, 0]
            a_.plot(t, res * 1e6, ',', color='0.6')
            a_.plot(grid, -dep * 1e6, '-', color='C0', lw=0.8)
            a_.axhline(-a.depth_ppm, color='r', lw=0.6, ls='--')
            a_.set_ylim(-4 * a.depth_ppm, 3 * a.depth_ppm)
            a_.set_ylabel(f'S{s} ppm', fontsize=8)
        ax[0, 0].set_title(f'KIC {a.kic} in TESS FFIs: grey residuals, blue {a.dur_h} h box mean, red = candidate depth', fontsize=9)
        ax[-1, 0].set_xlabel('MJD')
        fig.tight_layout(); fig.savefig(os.path.join(a.out, f'{a.kic}_tess.png'), dpi=80); plt.close(fig)
    print(json.dumps(dict(top_dips=dips[:10])))


if __name__ == '__main__':
    sys.exit(main())
