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
PRF_BASE = 'https://archive.stsci.edu/missions/kepler/fpc/prf/'
PRF_NAMES = ['extracted/kplr{:02d}.{}_2011265_prf.fits', 'kplr{:02d}.{}_2011265_prf.fits',
             'extracted/kplr{:02d}.{}_2011265_prf.fits.gz']
GAIA_EPOCH = 2016.0
_prf_cache = {}


def load_prf(module, output, column, row, cachedir):
    """Kepler PRF at (column, row) on module/output: inverse-distance mix of the 5 calibration PRFs.
    Returns a RectBivariateSpline over (drow, dcol) in pixels, normalised to unit total flux."""
    key = (module, output)
    if key not in _prf_cache:
        fn = _prf_file(module, output, cachedir)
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


def _prf_file(module, output, cachedir):
    """Find the Kepler PRF file for module/output: direct file names first, then any tarball in the MAST PRF
    folder (extracted into cachedir, outside the code tree; its contents are only read as FITS)."""
    import re, tarfile, urllib.request
    from astropy.utils.data import download_file
    for pat in PRF_NAMES:
        try:
            return download_file(PRF_BASE + pat.format(module, output), cache=True)
        except Exception:
            pass
    os.makedirs(cachedir, exist_ok=True)
    want = re.compile(r'kplr0?%d\.%d_\d+_prf\.fits(\.gz)?$' % (module, output))
    for root, _, files in os.walk(cachedir):
        for f in files:
            if want.search(f):
                return os.path.join(root, f)
    html = urllib.request.urlopen(PRF_BASE, timeout=60).read().decode('latin-1')
    tars = sorted(set(re.findall(r'href="([^"?/]+\.(?:tar|tgz|tar\.gz))"', html)))
    print('PRF folder tarballs:', tars, flush=True)
    for tb in tars:
        local = download_file(PRF_BASE + tb, cache=True)
        with tarfile.open(local) as tf:
            for m in tf.getmembers():
                if m.isfile() and want.search(os.path.basename(m.name)):
                    m.name = os.path.basename(m.name)
                    tf.extract(m, cachedir)
                    return os.path.join(cachedir, m.name)
    raise RuntimeError('no Kepler PRF file found for module %d output %d' % (module, output))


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
    cov = s2 * np.linalg.pinv(A.T @ A)
    out = []
    for h in range(1, nharm + 1):
        ia, ib = 2 * h - 1, 2 * h
        a, b = coef[ia], coef[ib]
        amp = math.hypot(a, b)
        ea, eb = math.sqrt(cov[ia, ia]), math.sqrt(cov[ib, ib])
        if amp > 0:
            var = (a * a * cov[ia, ia] + b * b * cov[ib, ib] + 2 * a * b * cov[ia, ib]) / amp ** 2
            err = math.sqrt(max(var, 0.0))
        else:
            err = ea
        out.append(dict(h=h, a=a, b=b, ea=ea, eb=eb, amp=amp, err=err))
    return out


def highpass(t, y, days):
    """Subtract a running median of width `days` (in cadences, from the median cadence)."""
    dt = np.median(np.diff(t))
    w = max(3, int(round(days / dt)) | 1)
    return y - ndimage.median_filter(y, size=w, mode='nearest')


def process_tpf(fn, sources, args, cachedir, inject=None):
    """Per-source light curves for one TPF. inject = (source index, signal(t) in e-/s) adds that signal to the
    pixels through the source's PRF. Pixels that are not finite in >10% of cadences are dropped (masked stamps).
    --shift gradient (Kepler): one common shift from the median image, plus pointing jitter as gradient
    regressors, smoothed over --hp days in a second pass. --shift percadence (K2): every cadence gets its own
    (dx, dy) from its flux-weighted centroid, and the PRFs are re-rendered at that shift."""
    with fits.open(fn) as h:
        d = h[1].data
        hd0, hd1, hd2 = h[0].header, h[1].header, h[2].header
        flux = np.array(d['FLUX'], float)
        t = np.array(d['TIME'], float)
        q = np.array(d['QUALITY'], int)
        pc = np.c_[[np.array(d[c], float) if c in d.names else np.full(len(t), np.nan) for c in ('POS_CORR1', 'POS_CORR2')]].T
        wcs = WCS(hd2)
        module, output = hd0.get('MODULE'), hd0.get('OUTPUT')
        col0, row0 = hd1['1CRV5P'], hd1['2CRV5P']
    n0, ny, nx = flux.shape
    fl2 = flux.reshape(n0, -1)
    pix_ok = np.isfinite(fl2).mean(0) > 0.9
    good = np.isfinite(t) & (q == 0) & np.all(np.isfinite(fl2[:, pix_ok]), axis=1)
    if args.k2:
        good &= t > np.nanmin(t) + 0.5   # first half day of a campaign settles thermally
    t, pix, pc = t[good], fl2[good][:, pix_ok], pc[good]
    jj, ii = np.mgrid[0:ny, 0:nx]
    ccd_cols, ccd_rows = (col0 + ii).ravel()[pix_ok], (row0 + jj).ravel()[pix_ok]
    tmid = 2010.0 + (np.nanmedian(t) + 2454833.0 - 2455197.5) / 365.25
    pos = []
    for s in sources:
        dt = tmid - GAIA_EPOCH
        ra = s['ra'] + s['pmra'] * dt / 3.6e6 / math.cos(math.radians(s['dec']))
        de = s['dec'] + s['pmdec'] * dt / 3.6e6
        x, y = wcs.all_world2pix([[ra, de]], 0)[0]
        pos.append((x, y))
    pos = np.array(pos)
    inside = (pos[:, 0] > -1.5) & (pos[:, 0] < nx + 0.5) & (pos[:, 1] > -1.5) & (pos[:, 1] < ny + 0.5)
    # free sources: the target, sources up to --dgfree mag fainter than it, and --include ones; fainter stamp
    # sources go into one composite image (Gaia-G-weighted PRFs) with a single free scale, so a crowded stamp
    # does not get dozens of degenerate free fluxes
    G0 = sources[0]['G']
    inc = set(getattr(args, 'include', []) or [])
    keep = [k for k in range(len(sources)) if inside[k] and
            (k == 0 or sources[k]['G'] <= G0 + args.dgfree or sources[k]['source_id'] in inc)]
    faint = [k for k in range(len(sources)) if inside[k] and k not in keep]
    fw = np.array([10 ** (-0.4 * (sources[k]['G'] - G0)) for k in faint])
    spl = load_prf(module, output, col0 + nx / 2, row0 + ny / 2, cachedir)
    med = np.median(pix, axis=0)
    npx = pix.shape[1]

    def model_imgs(dx, dy):
        im = [prf_image(spl, ccd_cols, ccd_rows, col0 + pos[k, 0] + dx, row0 + pos[k, 1] + dy) for k in keep]
        if faint:
            im.append(sum(w * prf_image(spl, ccd_cols, ccd_rows, col0 + pos[k, 0] + dx, row0 + pos[k, 1] + dy)
                          for w, k in zip(fw, faint)))
        return np.array(im)

    def resid(p):
        A = np.vstack(list(model_imgs(p[0], p[1])) + [np.ones(npx)]).T
        c, *_ = np.linalg.lstsq(A, med, rcond=None)
        return A @ c - med

    best = None
    starts = (-1.5, -0.5, 0, 0.5, 1.5) if args.k2 else (-0.5, 0, 0.5)
    for dx0 in starts:
        for dy0 in starts:
            r = optimize.least_squares(resid, [dx0, dy0], bounds=([-3, -3], [3, 3]))
            if best is None or r.cost < best.cost:
                best = r
    dx, dy = best.x
    imgs = model_imgs(dx, dy)
    A0 = np.vstack(list(imgs) + [np.ones(npx)]).T
    c0, *_ = np.linalg.lstsq(A0, med, rcond=None)
    nk = len(keep) + (1 if faint else 0)
    pix0 = pix
    if inject is not None and args.shift != 'percadence':
        kidx, sig = inject
        if kidx in keep:
            pix = pix + np.outer(sig(t), imgs[keep.index(kidx)])
    if args.shift == 'percadence':
        # Per-cadence pointing: fit the median-image model (fixed flux ratios) for scale, background and shift
        # (dx, dy) on every cadence. Cadences in windows where the signal itself could move the light
        # (args.shift_mask: transits, injections) get their shift interpolated from the cadences around them,
        # so the signal cannot be absorbed by the pointing. Then fluxes + background are fitted per cadence with
        # the PRFs rendered at that cadence's shift.
        cs = c0[:-1].copy()

        def fit_shifts(cs):
            def mimg(sx, sy):
                return model_imgs(dx + sx, dy + sy).T @ cs
            sh = np.zeros((len(t), 2))
            prev = np.zeros(2)
            for i in range(len(t)):
                def r1(p, i=i):
                    A = np.c_[mimg(p[0], p[1]), np.ones(npx)]
                    c, *_ = np.linalg.lstsq(A, pix0[i], rcond=None)
                    return A @ c - pix0[i]
                rr = optimize.least_squares(r1, prev, bounds=([-3, -3], [3, 3]), x_scale=0.1, xtol=1e-6)
                sh[i] = prev = rr.x
            return sh

        ckey = (fn, args.shift)
        cache = args.__dict__.setdefault('_shift_cache', {})
        if ckey in cache:       # injections only touch masked windows, so the shifts can be reused
            shifts, cs = cache[ckey]
        else:
            # Flux ratios from Gaia G (a pair a fraction of a pixel apart has ratios that the roll-smeared image
            # cannot pin down; G stands in for Kp, good to ~0.1-0.2 mag for ordinary colours); the total is
            # scaled to the median image.
            gG = np.array([sources[k]['G'] for k in keep] + ([G0] if faint else []))
            cs = 10 ** (-0.4 * (gG - gG.min()))
            cs *= c0[:-1].sum() / cs.sum()
            shifts = fit_shifts(cs)
            cache[ckey] = (shifts.copy(), cs.copy())
        msk = args.shift_mask(t) if getattr(args, 'shift_mask', None) else np.zeros(len(t), bool)
        if msk.any() and (~msk).sum() > 10:
            # masked cadences: predict the shift from the spacecraft pointing (POS_CORR1/2, which follows the
            # 6-h roll resets) fitted on the unmasked cadences within 1 day; plain interpolation if POS_CORR is
            # missing
            usepc = np.all(np.isfinite(pc))
            for i in np.nonzero(msk)[0]:
                near = (~msk) & (np.abs(t - t[i]) < 1.0)
                if usepc and near.sum() > 20:
                    X = np.c_[np.ones(near.sum()), pc[near]]
                    for j in (0, 1):
                        b, *_ = np.linalg.lstsq(X, shifts[near, j], rcond=None)
                        shifts[i, j] = np.r_[1.0, pc[i]] @ b
                else:
                    for j in (0, 1):
                        shifts[i, j] = np.interp(t[i], t[~msk], shifts[~msk, j])
        if inject is not None:
            kidx, sig = inject
            if kidx in keep:
                st = sig(t)
                pix = pix0.copy()
                j = keep.index(kidx)
                # inject at a position off by --inj-err px toward the nearest other stamp source, so the test
                # includes the model error (Gaia/WCS/PRF) rather than recovering its own PRF exactly
                oth = [kk for kk in keep if kk != kidx]
                if oth:
                    v = pos[min(oth, key=lambda kk: np.hypot(*(pos[kk] - pos[kidx])))] - pos[kidx]
                    v = v / max(np.hypot(*v), 1e-9) * args.inj_err
                else:
                    v = np.zeros(2)
                for i in np.nonzero(st)[0]:   # the injected star moves with the pointing
                    sh = (dx + shifts[i, 0] + v[0], dy + shifts[i, 1] + v[1])
                    pix[i] += st[i] * prf_image(spl, ccd_cols, ccd_rows, col0 + pos[kidx, 0] + sh[0],
                                                row0 + pos[kidx, 1] + sh[1])
        coef = np.zeros((nk + 1, len(t)))
        for i in range(len(t)):
            A = np.vstack(list(model_imgs(dx + shifts[i, 0], dy + shifts[i, 1])) + [np.ones(npx)]).T
            coef[:, i], *_ = np.linalg.lstsq(A, pix[i], rcond=None)
        shift_rms = [float(np.std(shifts[:, 0])), float(np.std(shifts[:, 1]))]
        c0 = np.r_[cs, c0[-1]]
    else:
        eps = 0.02
        Mx = (model_imgs(dx + eps, dy).T @ c0[:-1] - model_imgs(dx - eps, dy).T @ c0[:-1]) / (2 * eps)
        My = (model_imgs(dx, dy + eps).T @ c0[:-1] - model_imgs(dx, dy - eps).T @ c0[:-1]) / (2 * eps)
        A = np.vstack(list(imgs) + [np.ones(npx), Mx, My]).T
        # Pass 1: fluxes + background + jitter gradients per cadence. A flux transfer between two sources a
        # fraction of a pixel apart looks like a centroid shift, so per-cadence gradient terms are nearly
        # degenerate with it. Pass 2: smooth the jitter coefficients over --hp days (pointing drift is slow;
        # this removes any periodic part at the signal period) and refit fluxes + background with them fixed.
        coef, *_ = np.linalg.lstsq(A, pix.T, rcond=None)
        wj = max(3, int(round(args.hp / np.median(np.diff(t)))) | 1)
        cx = ndimage.median_filter(coef[nk + 1], size=wj, mode='nearest')
        cy = ndimage.median_filter(coef[nk + 2], size=wj, mode='nearest')
        coef, *_ = np.linalg.lstsq(A[:, :nk + 1], (pix - np.outer(cx, Mx) - np.outer(cy, My)).T, rcond=None)
        shift_rms = None
    lc = {sources[k]['source_id']: coef[j] for j, k in enumerate(keep)}
    info = dict(file=os.path.basename(fn), module=int(module), output=int(output), shift=[float(dx), float(dy)],
                shift_rms=shift_rms, n_pix=int(npx), n_faint_fixed=len(faint),
                faint_scale=float(c0[nk - 1] / max(1e-9, c0[0])) if faint else None,
                rms_med_resid=float(np.std(resid([dx, dy])) / max(1e-9, np.median(med))),
                n_cad=int(len(t)), sources_in_stamp=[sources[k]['source_id'] for k in keep],
                med_flux={sources[k]['source_id']: float(c0[j]) for j, k in enumerate(keep)},
                sep_pix={sources[k]['source_id']: [float(pos[k, 0] - pos[keep[0], 0]), float(pos[k, 1] - pos[keep[0], 1])]
                         for k in keep})
    info['_shifts'] = shifts if args.shift == 'percadence' else None
    return t, lc, info


def decorrelate(t, f, shifts, mask, slow=1.5):
    """K2: remove from one source's flux a quadratic function of the pointing shift (flux exchange from PRF
    mismatch follows the roll), fitted on cadences outside the signal windows (`mask`) after taking out a slow
    trend (running median over `slow` days, on the series with the windows filled by interpolation). The slow
    trend itself is left in: transit_depth() fits local baselines. The PRF is the one for the stamp centre
    (it changes negligibly across a stamp)."""
    if shifts is None:
        return f
    out = ~mask
    dtc = np.median(np.diff(t))
    w = max(3, int(round(slow / dtc)) | 1)
    ff = np.where(out, f, np.interp(t, t[out], f[out]))
    tr = ndimage.median_filter(ff, size=w, mode='nearest')
    r = f - tr
    sx, sy = shifts[:, 0] - np.median(shifts[:, 0]), shifts[:, 1] - np.median(shifts[:, 1])
    X = np.c_[np.ones_like(sx), sx, sy, sx * sx, sy * sy, sx * sy]
    b, *_ = np.linalg.lstsq(X[out], r[out], rcond=None)
    return f - X @ b + b[0]


def transit_depth(t, f, P, t0, dur):
    """Per-source transit depth (e-/s): each event's in-transit mean (|dt| < 0.4 dur) against a straight line
    fitted to its local out-of-transit data (0.75 dur < |dt| < 2.5 dur); weighted mean over events.
    Error from the out-of-transit residual scatter."""
    ok = np.isfinite(f)
    t, f = t[ok], f[ok]
    dt = (t - t0 + 0.5 * P) % P - 0.5 * P
    ep = np.round((t - t0 - dt) / P).astype(int)
    ds, ws = [], []
    for e in np.unique(ep):
        m = ep == e
        a = np.abs(dt[m])
        i_in, i_out = a < 0.4 * dur, (a > 0.75 * dur) & (a < 2.5 * dur)
        if i_in.sum() < 2 or i_out.sum() < 6:
            continue
        cf = np.polyfit(dt[m][i_out], f[m][i_out], 1)
        r = f[m][i_out] - np.polyval(cf, dt[m][i_out])
        s = np.std(r) * math.sqrt(1.0 / i_in.sum() + 1.0 / i_out.sum())
        ds.append(np.polyval(cf, dt[m][i_in]).mean() - f[m][i_in].mean())
        ws.append(1 / max(s, 1e-9) ** 2)
    if not ds:
        return None
    ds, ws = np.array(ds), np.array(ws)
    d = float(np.sum(ds * ws) / ws.sum())
    err = float(1 / math.sqrt(ws.sum()))
    chi = float(np.sum((ds - d) ** 2 * ws) / max(1, len(ds) - 1))
    mf = float(np.median(f))
    return dict(depth_e=d, err_e=err * max(1.0, math.sqrt(chi)), n_ev=int(len(ds)), med_flux=mf,
                depth_ppm=1e6 * d / mf if mf > 0 else None)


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
    ap.add_argument('--target', required=True, help='name for lightkurve, e.g. "KIC 6386677" or "EPIC 224999193"')
    ap.add_argument('--ra', type=float, help='default: RA_OBJ of the first TPF')
    ap.add_argument('--dec', type=float, help='default: DEC_OBJ of the first TPF')
    ap.add_argument('--period', type=float, required=True)
    ap.add_argument('--mode', choices=['harmonic', 'transit'], default='harmonic')
    ap.add_argument('--harm', type=int, default=2, help='harmonic mode: 1 = P, 2 = P/2 (ellipsoidal)')
    ap.add_argument('--t0-mjd', type=float, help='transit mode: mid-transit time, MJD')
    ap.add_argument('--dur-h', type=float, help='transit mode: duration, hours')
    ap.add_argument('--radius', type=float, default=30.0)
    ap.add_argument('--gmax', type=float, default=19.5)
    ap.add_argument('--include', nargs='*', default=[], help='Gaia source_ids always fitted (if in the stamp)')
    ap.add_argument('--dgfree', type=float, default=4.0, help='sources up to this many mag fainter than the target get '
                    'their own free flux; fainter ones share one composite')
    ap.add_argument('--hp', type=float, default=2.0, help='high-pass / jitter-smoothing window, days')
    ap.add_argument('--inject-period', type=float, default=0.0, help='harmonic mode: 0 = 1.2345 x period')
    ap.add_argument('--k2', action='store_true')
    ap.add_argument('--campaign', type=int)
    ap.add_argument('--shift', choices=['gradient', 'percadence'], help='default: percadence for K2, else gradient')
    ap.add_argument('--inj-err', type=float, default=0.1, help='K2 injections: position error, px')
    ap.add_argument('--tpfs', nargs='*', default=[])
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    a.shift = a.shift or ('percadence' if a.k2 else 'gradient')
    cachedir = os.path.expanduser('~/.prfcache')
    tpfs = a.tpfs
    if not tpfs:
        import lightkurve as lk
        kw = dict(author='K2', campaign=a.campaign) if a.k2 else dict(author='Kepler')
        sr = lk.search_targetpixelfile(a.target, cadence='long', **{k: v for k, v in kw.items() if v is not None})
        tpfs = [x.path for x in sr.download_all(download_dir='/tmp/tpf')]
    if a.ra is None or a.dec is None:
        h0 = fits.getheader(sorted(tpfs)[0], 0)
        a.ra, a.dec = float(h0['RA_OBJ']), float(h0['DEC_OBJ'])
    sources = gaia_sources(a.ra, a.dec, a.radius, max(a.gmax, 21.0))
    sources.sort(key=lambda s: math.hypot((s['ra'] - a.ra) * math.cos(math.radians(a.dec)), s['dec'] - a.dec))
    sources = [s for i, s in enumerate(sources) if i == 0 or s['G'] < a.gmax or s['source_id'] in a.include]
    ids_all = [s['source_id'] for s in sources]
    if a.mode == 'transit':
        t0 = a.t0_mjd - 54832.5          # MJD -> BKJD
        dur = a.dur_h / 24.0
        P = a.period

        def _win(tt, tc):
            return np.abs((tt - tc + 0.5 * P) % P - 0.5 * P) < 0.75 * dur
        a.shift_mask = lambda tt: _win(tt, t0) | _win(tt, t0 + 0.37 * P)

        def meas(t, f, shifted=False):
            return transit_depth(t, f, P, t0 + (0.37 * P if shifted else 0.0), dur)
    else:
        P = a.period
        Pi = a.inject_period or 1.2345 * P

    per_q, series = [], {}
    for fn in sorted(tpfs):
        try:
            t, lc, info = process_tpf(fn, sources, a, cachedir)
            shifts = info.pop('_shifts')
            if a.mode == 'transit':
                lc = {k: decorrelate(t, v, shifts, a.shift_mask(t)) for k, v in lc.items()}
        except Exception as e:
            per_q.append(dict(file=os.path.basename(fn), error=repr(e)[:300]))
            continue
        q = dict(info)
        q['meas'] = {}
        for sid, f in lc.items():
            if a.mode == 'transit':
                m = meas(t, f)
                if m:
                    q['meas'][sid] = m
            else:
                try:
                    m = measure(t, f, P, a.hp)
                except Exception:
                    m = None
                if m is None:
                    continue
                fit, mf, tt, yy = m
                hf = fit[a.harm - 1]
                q['meas'][sid] = dict(amp_e=hf['amp'], err_e=hf['err'], a=hf['a'], b=hf['b'],
                                      frac_ppm=1e6 * hf['amp'] / mf if mf > 0 else None, med_flux=mf)
                if mf > 0 and np.isfinite(hf['err']) and hf['err'] > 0 and hf['ea'] > 0 and hf['eb'] > 0:
                    series.setdefault(sid, []).append((tt, yy / mf, mf, hf))
        # injection into the target and each of the (up to) 3 next-nearest stamp sources, one at a time
        ids = info['sources_in_stamp'][:3] + [x for x in a.include if x in info['sources_in_stamp'][3:]]
        q['inject'] = {}
        if a.mode == 'transit':
            tot = sum(max(0.0, v['depth_e']) for v in q['meas'].values()) or 1.0
            amp = 3.0 * max(tot, 5 * max([v['err_e'] for v in q['meas'].values()] or [1.0]))

            def sig(tt, amp=amp):
                dt = (tt - (t0 + 0.37 * P) + 0.5 * P) % P - 0.5 * P
                return np.where(np.abs(dt) < 0.5 * dur, -amp, 0.0)
        else:
            amp = 10.0 * max(1.0, q['meas'].get(ids[0], {}).get('amp_e', 0.0))

            def sig(tt, amp=amp):
                return amp * np.cos(2 * np.pi * tt / Pi)
        for sid_inj in ids:
            try:
                ti, lci, ii = process_tpf(fn, sources, a, cachedir, inject=(ids_all.index(sid_inj), sig))
                if a.mode == 'transit':
                    lci = {k: decorrelate(ti, v, ii['_shifts'], a.shift_mask(ti)) for k, v in lci.items()}
            except Exception as e:
                q['inject'][sid_inj] = dict(error=repr(e)[:200])
                continue
            rec = {}
            for sid in ids:
                if a.mode == 'transit':
                    m0, m1 = meas(ti, lc[sid], True), meas(ti, lci[sid], True)
                    if m0 and m1:
                        rec[sid] = dict(frac=(m1['depth_e'] - m0['depth_e']) / amp, err=m1['err_e'] / amp)
                else:
                    m = measure(ti, lci[sid], Pi, a.hp)
                    if m:
                        rec[sid] = dict(frac=m[0][0]['a'] / amp, err=m[0][0]['err'] / amp)  # in-phase cosine part
            q['inject'][sid_inj] = dict(injected_e=amp, recovered=rec)
        per_q.append(q)
        print(json.dumps({k: q[k] for k in ('file', 'shift', 'shift_rms', 'meas')}, default=float)[:1500], flush=True)

    comb = {}
    if a.mode == 'transit':
        acc = {}
        for q in per_q:
            for sid, m in q.get('meas', {}).items():
                acc.setdefault(sid, []).append(m)
        for sid, lst in acc.items():
            w = np.array([1 / m['err_e'] ** 2 for m in lst])
            d = float(np.sum([m['depth_e'] for m in lst] * w) / w.sum())
            mf = float(np.median([m['med_flux'] for m in lst]))
            comb[sid] = dict(depth_e=d, err_e=float(1 / math.sqrt(w.sum())), snr=d * math.sqrt(w.sum()),
                             depth_ppm=1e6 * d / mf if mf > 0 else None, med_flux=mf, n_tpf=len(lst))
    else:
        for sid, lst in series.items():
            # (1) relative: the quarters' high-passed series, each divided by the source's own median flux,
            #     fitted together (phase-coherent over the mission); (2) e-/s: inverse-variance mean of the
            #     per-quarter cosine and sine components
            tt = np.concatenate([x[0] for x in lst])
            yy = np.concatenate([x[1] for x in lst])
            hf = harmonic_fit(tt, yy, P)[a.harm - 1]
            wa = np.array([1 / x[3]['ea'] ** 2 for x in lst])
            wb = np.array([1 / x[3]['eb'] ** 2 for x in lst])
            ca = float(np.sum([x[3]['a'] for x in lst] * wa) / wa.sum())
            cb = float(np.sum([x[3]['b'] for x in lst] * wb) / wb.sum())
            eca, ecb = 1 / math.sqrt(wa.sum()), 1 / math.sqrt(wb.sum())
            e = float(math.sqrt((ca * eca) ** 2 + (cb * ecb) ** 2) / max(math.hypot(ca, cb), 1e-12))
            comb[sid] = dict(amp_ppm=1e6 * hf['amp'], err_ppm=1e6 * hf['err'],
                             snr=hf['amp'] / hf['err'] if hf['err'] else None,
                             amp_e=math.hypot(ca, cb), a_e=ca, b_e=cb, err_e=e, snr_e=math.hypot(ca, cb) / e,
                             med_flux=float(np.median([x[2] for x in lst])), n_tpf=len(lst))
    leak = {}
    for q in per_q:
        for sid_inj, d in q.get('inject', {}).items():
            for sid, r in d.get('recovered', {}).items():
                leak.setdefault(sid_inj, {}).setdefault(sid, []).append(r['frac'])
    leak = {k: {s: dict(median=float(np.median(v)), n=len(v)) for s, v in d.items()} for k, d in leak.items()}
    srcs = [dict(s, sep_arcsec=3600 * math.hypot((s['ra'] - a.ra) * math.cos(math.radians(a.dec)), s['dec'] - a.dec))
            for s in sources[:10]]
    out = dict(target=a.target, mode=a.mode, period=P, sources=srcs, combined=comb, leakage=leak, per_tpf=per_q)
    json.dump(out, open(a.out, 'w'), indent=1, default=float)
    print('SOURCES', json.dumps([(s['source_id'], round(s['G'], 2), round(s['sep_arcsec'], 2)) for s in srcs]))
    print('COMBINED', json.dumps(comb, default=float))
    print('LEAKAGE', json.dumps(leak, default=float))


if __name__ == '__main__':
    main()
