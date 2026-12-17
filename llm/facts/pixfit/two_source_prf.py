#!/usr/bin/env python3
"""Two-source (multi-source) PRF photometry of a Kepler or K2 target pixel file, to decide which of two close
stars carries a periodic signal.

For each TPF (one Kepler quarter or K2 campaign):
  1. Build the Kepler PRF for the TPF's module/output (5 calibration PRFs from the MAST PRF files, interpolated
     to the star's CCD position by inverse distance).
  2. Place every Gaia DR3 source within --radius arcsec (G < --gmax) at its pixel position (WCS of the TPF
     aperture extension, Gaia positions propagated to the TPF mid-time with proper motion). Relative positions
     are fixed by Gaia; one common shift (dx, dy) is fitted to the median image.
  3. Per cadence, linear least squares: pixels = sum_k f_k(t) PRF_k + b(t) + c_x(t) dM/dx + c_y(t) dM/dy,
     where M is the median-image model (the gradient terms absorb pointing jitter). This gives a light curve
     f_k(t) for every source.
  4. Each source's light curve is high-passed (running median over --hp days) and a harmonic model at the
     signal period P (and P/2, P/3) is fitted; amplitudes are reported in e-/s (additive between sources) and
     as a fraction of each source's own flux.
  5. Injection test (--inject): a sinusoid at an unrelated period, with the amplitude of the measured signal,
     is added to the pixels as PRF_k x signal for each source k in turn; the same pipeline measures how much of
     it each source's light curve recovers (the leakage matrix at this separation).

Output: JSON with per-TPF and combined (inverse-variance) amplitudes per source and the leakage matrix.
Usage: two_source_prf.py --target "KIC 6386677" --ra .. --dec .. --period 0.657233 --out out.json [--k2]
"""
import argparse, json, math, os, sys, warnings
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy import interpolate, optimize, ndimage

warnings.filterwarnings('ignore')
PRF_URL = 'https://archive.stsci.edu/missions/kepler/fpc/prf/extracted/kplr{:02d}.{}_2011265_prf.fits'
GAIA_EPOCH = 2016.0
_prf_cache = {}


def load_prf(module, output, column, row, cachedir):
    """Kepler PRF at (column, row) on module/output: inverse-distance mix of the 5 calibration PRFs.
    Returns a RectBivariateSpline over (drow, dcol) in pixels, normalised to unit total flux."""
    key = (module, output)
    if key not in _prf_cache:
        from astropy.utils.data import download_file
        fn = download_file(PRF_URL.format(module, output), cache=True)
        with fits.open(fn) as h:
            _prf_cache[key] = [(h[i].data.astype(float), h[i].header) for i in range(1, 6)]
    prfs = _prf_cache[key]
    d = np.array([math.hypot(column - hd['CRVAL1P'], row - hd['CRVAL2P']) for _, hd in prfs])
    w = 1.0 / np.maximum(d, 1.0)
    w /= w.sum()
    prf = sum(wi * p for wi, (p, _) in zip(w, prfs))
    hd = prfs[0][1]
    cd1, cd2 = hd['CDELT1P'], hd['CDELT2P']
    ny, nx = prf.shape
    cols = (np.arange(nx) - (nx - 1) / 2.0) * cd1
    rows = (np.arange(ny) - (ny - 1) / 2.0) * cd2
    prf = prf / (prf.sum() * cd1 * cd2)
    return interpolate.RectBivariateSpline(rows, cols, prf, kx=3, ky=3)


def prf_image(spline, ccd_cols, ccd_rows, col0, row0):
    """PRF sampled at the pixel centres (the PRF already includes the pixel response); unit total flux."""
    dr = ccd_rows - row0
    dc = ccd_cols - col0
    img = spline.ev(dr.ravel(), dc.ravel()).reshape(dr.shape)
    return np.clip(img, 0, None)


def _f(v):
    try:
        v = float(v)
        return v if np.isfinite(v) else 0.0
    except Exception:
        return 0.0


def gaia_sources(ra, dec, radius, gmax):
    from astroquery.gaia import Gaia
    Gaia.ROW_LIMIT = -1
    q = (f"SELECT source_id, ra, dec, pmra, pmdec, phot_g_mean_mag FROM gaiadr3.gaia_source WHERE "
         f"CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra}, {dec}, {radius / 3600.0})) = 1 "
         f"AND phot_g_mean_mag < {gmax}")
    t = Gaia.launch_job(q).get_results()
    out = []
    for r in t:
        g = {k.lower(): r[k] for k in t.colnames}
        out.append(dict(source_id=str(g['source_id']), ra=float(g['ra']), dec=float(g['dec']),
                        pmra=_f(g['pmra']), pmdec=_f(g['pmdec']), G=float(g['phot_g_mean_mag'])))
    return out


def harmonic_fit(t, y, P, nharm=3):
    """Least squares y = c + sum_h a_h cos(2 pi h t/P) + b_h sin(2 pi h t/P); returns amplitudes and errors
    per harmonic (errors from the residual scatter)."""
    cols = [np.ones_like(t)]
    for h in range(1, nharm + 1):
        ph = 2 * np.pi * h * t / P
        cols += [np.cos(ph), np.sin(ph)]
    A = np.vstack(cols).T
    coef, *_ = np.linalg.lstsq(A, y, rcond=None)
    res = y - A @ coef
    s2 = np.sum(res ** 2) / max(1, len(y) - A.shape[1])
    cov = s2 * np.linalg.inv(A.T @ A)
    out = []
    for h in range(1, nharm + 1):
        a, b = coef[2 * h - 1], coef[2 * h]
        amp = math.hypot(a, b)
        # error of the amplitude (radial) and the vector components
        ea, eb = math.sqrt(cov[2 * h - 1, 2 * h - 1]), math.sqrt(cov[2 * h, 2 * h])
        out.append(dict(h=h, a=a, b=b, amp=amp, err=math.sqrt((a * ea) ** 2 + (b * eb) ** 2) / amp if amp else ea))
    return out


def highpass(t, y, days):
    """Subtract a running median of width `days` (in cadences, from the median cadence)."""
    dt = np.median(np.diff(t))
    w = max(3, int(round(days / dt)) | 1)
    return y - ndimage.median_filter(y, size=w, mode='nearest')


def process_tpf(fn, sources, args, cachedir, inject=None):
    """Returns per-source light curves (t, flux) for one TPF; inject = (k, P_inj, amp_e) adds a sinusoid."""
    with fits.open(fn) as h:
        d = h[1].data
        hd0, hd1, hd2 = h[0].header, h[1].header, h[2].header
        flux = np.array(d['FLUX'], float)
        t = np.array(d['TIME'], float)
        q = np.array(d['QUALITY'], int)
        wcs = WCS(hd2)
        module, output = hd0.get('MODULE'), hd0.get('OUTPUT')
        col0, row0 = hd1['1CRV5P'], hd1['2CRV5P']
        aper = h[2].data
    good = np.isfinite(t) & (q == 0) & np.all(np.isfinite(flux.reshape(len(t), -1)), axis=1)
    t, flux = t[good], flux[good]
    ny, nx = flux.shape[1:]
    jj, ii = np.mgrid[0:ny, 0:nx]
    ccd_cols, ccd_rows = col0 + ii, row0 + jj
    tmid = 2010.0 + (np.nanmedian(t) + 2454833.0 - 2455197.5) / 365.25
    pos = []
    for s in sources:
        dt = tmid - GAIA_EPOCH
        ra = s['ra'] + s['pmra'] * dt / 3.6e6 / math.cos(math.radians(s['dec']))
        de = s['dec'] + s['pmdec'] * dt / 3.6e6
        x, y = wcs.all_world2pix([[ra, de]], 0)[0]
        pos.append((x, y))
    pos = np.array(pos)
    inside = (pos[:, 0] > -2) & (pos[:, 0] < nx + 1) & (pos[:, 1] > -2) & (pos[:, 1] < ny + 1)
    keep = [k for k in range(len(sources)) if inside[k]]
    spl = load_prf(module, output, col0 + nx / 2, row0 + ny / 2, cachedir)
    med = np.nanmedian(flux, axis=0)

    def model_imgs(dx, dy):
        return np.array([prf_image(spl, ccd_cols, ccd_rows, col0 + pos[k, 0] + dx, row0 + pos[k, 1] + dy)
                         for k in keep])

    def resid(p):
        imgs = model_imgs(p[0], p[1])
        A = np.vstack([im.ravel() for im in imgs] + [np.ones(nx * ny)]).T
        c, *_ = np.linalg.lstsq(A, med.ravel(), rcond=None)
        return (A @ c - med.ravel())

    best = None
    for dx0 in (-0.5, 0, 0.5):
        for dy0 in (-0.5, 0, 0.5):
            r = optimize.least_squares(resid, [dx0, dy0], bounds=([-3, -3], [3, 3]))
            if best is None or r.cost < best.cost:
                best = r
    dx, dy = best.x
    imgs = model_imgs(dx, dy)
    # gradient of the median model for jitter
    A0 = np.vstack([im.ravel() for im in imgs] + [np.ones(nx * ny)]).T
    c0, *_ = np.linalg.lstsq(A0, med.ravel(), rcond=None)
    eps = 0.02
    Mx = (np.tensordot(c0[:-1], model_imgs(dx + eps, dy), 1) - np.tensordot(c0[:-1], model_imgs(dx - eps, dy), 1)) / (2 * eps)
    My = (np.tensordot(c0[:-1], model_imgs(dx, dy + eps), 1) - np.tensordot(c0[:-1], model_imgs(dx, dy - eps), 1)) / (2 * eps)
    A = np.vstack([im.ravel() for im in imgs] + [np.ones(nx * ny), Mx.ravel(), My.ravel()]).T
    pix = flux.reshape(len(t), -1).copy()
    if inject is not None:
        kidx, Pi, ampe = inject
        if kidx in keep:
            j = keep.index(kidx)
            unit = imgs[j].ravel()
            pix += np.outer(ampe * np.cos(2 * np.pi * t / Pi), unit)
    # Pass 1: fluxes + background + jitter gradients per cadence. A flux transfer between two sources a fraction
    # of a pixel apart looks like a centroid shift, so per-cadence gradient terms are nearly degenerate with it.
    # Pass 2: smooth the jitter coefficients over --hp days (pointing drift is slow; this removes any periodic
    # part at the signal period) and refit fluxes + background with the jitter term fixed.
    coef, *_ = np.linalg.lstsq(A, pix.T, rcond=None)
    nk = len(keep)
    dtc = np.median(np.diff(t))
    wj = max(3, int(round(args.hp / dtc)) | 1)
    cx = ndimage.median_filter(coef[nk + 1], size=wj, mode='nearest')
    cy = ndimage.median_filter(coef[nk + 2], size=wj, mode='nearest')
    pix2 = pix - np.outer(cx, Mx.ravel()) - np.outer(cy, My.ravel())
    coef, *_ = np.linalg.lstsq(A[:, :nk + 1], pix2.T, rcond=None)
    lc = {sources[k]['source_id']: coef[j] for j, k in enumerate(keep)}
    info = dict(file=os.path.basename(fn), module=int(module), output=int(output), shift=[float(dx), float(dy)],
                rms_med_resid=float(np.std(resid([dx, dy])) / max(1e-9, np.median(med))),
                n_cad=int(len(t)), sources_in_stamp=[sources[k]['source_id'] for k in keep],
                med_flux={sources[k]['source_id']: float(c0[j]) for j, k in enumerate(keep)},
                sep_pix={sources[k]['source_id']: [float(pos[k, 0] - pos[keep[0], 0]), float(pos[k, 1] - pos[keep[0], 1])]
                         for k in keep})
    return t, lc, info


def measure(t, f, P, hp):
    """Amplitudes (e-/s) of harmonics at P in one source's light curve."""
    ok = np.isfinite(f)
    t, f = t[ok], f[ok]
    if len(t) < 100:
        return None
    y = highpass(t, f, hp)
    clip = np.abs(y - np.median(y)) < 5 * 1.4826 * np.median(np.abs(y - np.median(y)))
    return harmonic_fit(t[clip], y[clip], P), float(np.median(f)), t[clip], y[clip]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--target', required=True)
    ap.add_argument('--ra', type=float, required=True)
    ap.add_argument('--dec', type=float, required=True)
    ap.add_argument('--period', type=float, required=True)
    ap.add_argument('--harm', type=int, default=2, help='harmonic of interest: 1 = P, 2 = P/2 (ellipsoidal)')
    ap.add_argument('--radius', type=float, default=20.0)
    ap.add_argument('--gmax', type=float, default=19.5)
    ap.add_argument('--hp', type=float, default=2.0, help='high-pass window, days')
    ap.add_argument('--inject-period', type=float, default=0.0, help='0 = 1.2345 x period')
    ap.add_argument('--k2', action='store_true')
    ap.add_argument('--tpfs', nargs='*', default=[])
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    cachedir = os.path.expanduser('~/.prfcache')
    sources = gaia_sources(a.ra, a.dec, a.radius, a.gmax)
    sources.sort(key=lambda s: math.hypot((s['ra'] - a.ra) * math.cos(math.radians(a.dec)), s['dec'] - a.dec))
    tpfs = a.tpfs
    if not tpfs:
        import lightkurve as lk
        sr = lk.search_targetpixelfile(a.target, author='K2' if a.k2 else 'Kepler', cadence='long')
        tpfs = [x.path if hasattr(x, 'path') else x.hdu.filename() for x in sr.download_all(download_dir='/tmp/tpf')]
    Pi = a.inject_period or 1.2345 * a.period
    per_q, series = [], {}
    for fn in sorted(tpfs):
        try:
            t, lc, info = process_tpf(fn, sources, a, cachedir)
        except Exception as e:
            per_q.append(dict(file=os.path.basename(fn), error=repr(e)[:200]))
            continue
        q = dict(info)
        q['amp'] = {}
        for sid, f in lc.items():
            m = measure(t, f, a.period, a.hp)
            if m is None:
                continue
            fit, mf, tt, yy = m
            hf = fit[a.harm - 1]
            q['amp'][sid] = dict(amp_e=hf['amp'], err_e=hf['err'], a=hf['a'], b=hf['b'], frac_ppm=1e6 * hf['amp'] / mf,
                                 med_flux=mf)
            series.setdefault(sid, []).append((tt, yy, mf))
        # injection into the two brightest stamp sources (target first, then the next nearest)
        ids = info['sources_in_stamp'][:2]
        tgt_amp = 10.0 * max(1.0, q['amp'].get(ids[0], {}).get('amp_e', 0.0))  # linear, so inject well above noise
        q['inject'] = {}
        for kk, sid_inj in enumerate(ids):
            kidx = [s['source_id'] for s in sources].index(sid_inj)
            try:
                ti, lci, _ = process_tpf(fn, sources, a, cachedir, inject=(kidx, Pi, max(tgt_amp, 1e-3)))
            except Exception as e:
                q['inject'][sid_inj] = dict(error=repr(e)[:200])
                continue
            rec = {}
            for sid in ids:
                m = measure(ti, lci[sid], Pi, a.hp)
                if m is None:
                    continue
                hf = m[0][0]
                rec[sid] = dict(amp_e=hf['a'], err_e=hf['err'])   # cosine component = in-phase recovery
            q['inject'][sid_inj] = dict(injected_e=max(tgt_amp, 1e-3), recovered=rec)
        per_q.append(q)
        print(json.dumps({k: q[k] for k in ('file', 'shift', 'amp')}, default=float)[:600], flush=True)
    # combined: inverse-variance mean of the complex amplitude, phase aligned on the full baseline
    comb = {}
    for sid, lst in series.items():
        tt = np.concatenate([x[0] for x in lst])
        yy = np.concatenate([x[1] for x in lst])
        fit = harmonic_fit(tt, yy, a.period)
        hf = fit[a.harm - 1]
        mf = float(np.median([x[2] for x in lst]))
        comb[sid] = dict(amp_e=hf['amp'], err_e=hf['err'], snr=hf['amp'] / hf['err'] if hf['err'] else None,
                         frac_ppm=1e6 * hf['amp'] / mf, med_flux=mf)
    leak = {}
    for q in per_q:
        for sid_inj, d in q.get('inject', {}).items():
            if 'recovered' not in d:
                continue
            for sid, r in d['recovered'].items():
                leak.setdefault(sid_inj, {}).setdefault(sid, []).append(r['amp_e'] / d['injected_e'])
    leak = {k: {s: dict(median=float(np.median(v)), n=len(v)) for s, v in d.items()} for k, d in leak.items()}
    out = dict(target=a.target, period=a.period, harmonic=a.harm, inject_period=Pi,
               sources=[dict(s, sep_arcsec=3600 * math.hypot((s['ra'] - a.ra) * math.cos(math.radians(a.dec)),
                                                              s['dec'] - a.dec)) for s in sources[:8]],
               combined=comb, leakage=leak, per_tpf=per_q)
    json.dump(out, open(a.out, 'w'), indent=1, default=float)
    print('COMBINED', json.dumps(comb, default=float))
    print('LEAKAGE', json.dumps(leak, default=float))


if __name__ == '__main__':
    main()
