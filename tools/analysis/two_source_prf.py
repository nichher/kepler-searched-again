#!/usr/bin/env python3
"""Multi-source PRF photometry of Kepler / K2 target pixel files: which of several close stars carries a periodic
signal?  (v2, after the MAI-2 review: ensemble-based, bootstrap errors, independent-PRF injections.)

For each TPF (one Kepler quarter or K2 campaign):
  1. Kepler PRF for the TPF's module/output (5 calibration PRFs, inverse-distance mix). The calibration arrays are
     clipped at zero and normalised BEFORE the spline is built; every rendered source image is then renormalised
     on a full-support lattice at its own sub-pixel phase, so the effective normalisation cannot depend on phase
     (check_prf_norm() measures the raw lattice sum at several phases and gates on it).
  2. Gaia DR3 sources within --radius arcsec, placed with the TPF WCS (proper motion to mid-time). One common shift
     (dx, dy) is fitted to the median image (pixel-weighted by 1/median FLUX_ERR).
  3. Per cadence, weighted linear least squares: pixels = sum_k f_k(t) PRF_k + b(t) [+ gradient terms for
     Kepler jitter], giving a light curve per source. The design-matrix condition number is recorded.
  4. NOMINAL result: harmonic amplitudes at P (Kepler) or per-event transit depths (K2), with errors from a
     moving-block residual bootstrap (harmonics) or a whole-event bootstrap (transits) plus an off-phase empirical
     error (transits); the old iid errors are kept for comparison only.
  5. ENSEMBLE: --ens draws, each with (a) relative source positions perturbed (sky-frame offset of each neighbour,
     uniform disc, stratified directions and magnitudes, radius = max(--pos-radius, nsig x Gaia DR3 position error
     propagated to the TPF epochs incl. proper-motion error); plus a detector-frame offset per TPF for EVERY source
     (target too) with radius = max(--tpf-pos-radius, nsig x the WCS/PRF-centroid residual measured from the
     isolated field stars of that TPF), correlated between sources with --wcs-corr), (b) a perturbed PRF
     width/ellipticity (--prf-sigma), (c) one bootstrap noise realisation. In each draw the source with the
     largest signed signal wins. A host is called only if it wins in >= --cl of the draws AND its signal is
     >= --zmin sigma (ensemble scatter, or off-phase error if larger).
  6. INJECTIONS (run BEFORE the verdict is final): a signal of 1-2 x the measured amplitude is injected into the
     called host (and the target / nearest neighbours) with an independently perturbed PRF (position offset in 8
     directions x 3 magnitudes, shape scale error) and recovered with the nominal PRF; the recovery is
     baseline-subtracted. Leakage percentiles are reported.
  7. VETOES: the ensemble verdict is downgraded to INCONCLUSIVE if (a) the injected host signal is attributed to
     another candidate (it recovers >= the host itself) in > --leak-flip-max (5 %) of the injections, or the median
     leakage into another candidate exceeds --leak-median-max (25 %) of the host recovery, or the injection into
     the host is not recovered in enough trials; (b) transit mode with fewer than --min-events (4) usable events
     (the whole-event bootstrap is unstable). 'verdict_ensemble' keeps the pre-veto verdict; 'vetoes' lists reasons.
Usage: two_source_prf.py --target "KIC 6386677" --ra .. --dec .. --period 0.657233 --out out.json [--k2 ...]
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
PIX_ARCSEC = 3.98
_prf_cache = {}


# --------------------------------------------------------------------------------------------------------------
# PRF model: clip + normalise the calibration array first; renormalise each rendered image at its own phase
# --------------------------------------------------------------------------------------------------------------
class PRF:
    """Spline of a PRF density (unit integral over the plane, pixel units), zero outside its support.
    The oversampled array is clipped at zero BEFORE normalising (so negative calibration noise cannot leave the
    total different from 1)."""

    def __init__(self, arr, cd1, cd2):
        arr = np.clip(np.asarray(arr, float), 0, None)
        arr = arr / (arr.sum() * cd1 * cd2)
        ny, nx = arr.shape
        self.cols = (np.arange(nx) - (nx - 1) / 2.0) * cd1
        self.rows = (np.arange(ny) - (ny - 1) / 2.0) * cd2
        self.hc, self.hr = abs(self.cols[0]), abs(self.rows[0])
        self.arr = arr
        self.spl = interpolate.RectBivariateSpline(self.rows, self.cols, arr, kx=3, ky=3)

    def ev(self, dr, dc):
        dr, dc = np.asarray(dr, float), np.asarray(dc, float)
        out = np.zeros(dr.shape)
        m = (np.abs(dr) <= self.hr) & (np.abs(dc) <= self.hc)
        if m.any():
            out[m] = self.spl.ev(dr[m], dc[m])
        return out


def load_prf(module, output, column, row, cachedir):
    """Kepler PRF at (column, row) on module/output: inverse-distance mix of the 5 calibration PRFs (each clipped
    and normalised first)."""
    key = (module, output)
    if key not in _prf_cache:
        fn = _prf_file(module, output, cachedir)
        with fits.open(fn) as h:
            _prf_cache[key] = [(h[i].data.astype(float), h[i].header) for i in range(1, 6)]
    prfs = _prf_cache[key]
    d = np.array([math.hypot(column - hd['CRVAL1P'], row - hd['CRVAL2P']) for _, hd in prfs])
    w = 1.0 / np.maximum(d, 1.0)
    w /= w.sum()
    hd = prfs[0][1]
    cd1, cd2 = hd['CDELT1P'], hd['CDELT2P']
    prf = sum(wi * np.clip(p, 0, None) / np.clip(p, 0, None).sum() for wi, (p, _) in zip(w, prfs))
    return PRF(prf, cd1, cd2)


def lattice_sum(prf, col0, row0, scale=(1.0, 1.0), clip=True):
    """Sum of the (optionally clipped) PRF density over the full integer-pixel lattice covering its support, for a
    star at (col0, row0). For a true PRF (which includes the pixel response) this is 1 at every sub-pixel phase."""
    sx, sy = scale
    R = int(math.ceil(max(prf.hc * sx, prf.hr * sy))) + 1
    rr = np.round(row0) + np.arange(-R, R + 1)
    cc = np.round(col0) + np.arange(-R, R + 1)
    C, Rw = np.meshgrid(cc, rr)
    v = prf.ev((Rw - row0) / sy, (C - col0) / sx) / (sx * sy)
    if clip:
        v = np.clip(v, 0, None)
    return float(v.sum())


def prf_image(prf, ccd_cols, ccd_rows, col0, row0, scale=(1.0, 1.0), renorm=True):
    """PRF sampled at pixel centres (the PRF already includes the pixel response). scale = (sx, sy) widens the
    PRF (a shape perturbation). With renorm the image is divided by the clipped full-lattice sum at this source's
    phase, so a full-support image sums to exactly 1 whatever the phase."""
    sx, sy = scale
    img = np.clip(prf.ev((ccd_rows - row0) / sy, (ccd_cols - col0) / sx), 0, None) / (sx * sy)
    if renorm:
        img = img / lattice_sum(prf, col0, row0, scale)
    return img


def check_prf_norm(prf, nphase=4, tol=0.01, scale=(1.0, 1.0)):
    """Raw (unrenormalised, unclipped) lattice sum at nphase x nphase sub-pixel phases; returns (max |sum-1|, sums).
    Raises ValueError if the deviation exceeds tol (the PRF would have a phase-dependent effective normalisation)."""
    sums = []
    for fx in np.arange(nphase) / nphase:
        for fy in np.arange(nphase) / nphase:
            sums.append(lattice_sum(prf, 100.0 + fx, 100.0 + fy, scale, clip=False))
    sums = np.array(sums)
    dev = float(np.max(np.abs(sums - 1.0)))
    if dev > tol:
        raise ValueError('PRF lattice sum deviates from 1 by %.4f (> %.4f) across sub-pixel phases' % (dev, tol))
    return dev, sums


def _prf_file(module, output, cachedir):
    """Find the Kepler PRF file for module/output: direct file names first, then any tarball in the MAST PRF
    folder (extracted into cachedir, outside the code tree; its contents are only read as FITS)."""
    import re, tarfile, urllib.request
    from astropy.utils.data import download_file
    for pat in PRF_NAMES:
        for attempt in range(3):
            try:
                return download_file(PRF_BASE + pat.format(module, output), cache=True)
            except Exception as e:
                if '404' in repr(e) or 'Not Found' in repr(e):
                    break
                import time
                time.sleep(3 * (attempt + 1))
    os.makedirs(cachedir, exist_ok=True)
    want = re.compile(r'kplr0?%d\.%d_\d+_prf\.fits(\.gz)?$' % (module, output))
    for root, _, files in os.walk(cachedir):
        for f in files:
            if want.search(f):
                return os.path.join(root, f)
    html = None
    for attempt in range(5):            # MAST drops connections now and then
        try:
            html = urllib.request.urlopen(PRF_BASE, timeout=60).read().decode('latin-1')
            break
        except Exception as e:
            print('PRF folder listing attempt %d failed: %r' % (attempt + 1, e), flush=True)
            import time
            time.sleep(5 * (attempt + 1))
    if html is None:
        raise RuntimeError('could not list the MAST PRF folder')
    tars = sorted(set(re.findall(r'href="([^"?/]+\.(?:tar|tgz|tar\.gz))"', html)))
    print('PRF folder tarballs:', tars, flush=True)
    for tb in tars:
        local = None
        for attempt in range(4):
            try:
                local = download_file(PRF_BASE + tb, cache=True)
                break
            except Exception as e:
                print('PRF tarball %s attempt %d failed: %r' % (tb, attempt + 1, e), flush=True)
                import time
                time.sleep(5 * (attempt + 1))
        if local is None:
            continue
        with tarfile.open(local) as tf:
            for m in tf.getmembers():
                if m.isfile() and want.search(os.path.basename(m.name)):
                    m.name = os.path.basename(m.name)
                    tf.extract(m, cachedir)
                    return os.path.join(cachedir, m.name)
    raise RuntimeError('no Kepler PRF file found for module %d output %d' % (module, output))


def _f(v):
    try:
        v = float(v)
        return v if np.isfinite(v) else 0.0
    except Exception:
        return 0.0


def gaia_sources(ra, dec, radius, gmax):
    from astroquery.gaia import Gaia
    Gaia.ROW_LIMIT = -1
    q = (f"SELECT source_id, ra, dec, pmra, pmdec, phot_g_mean_mag, ra_error, dec_error, pmra_error, pmdec_error, "
         f"astrometric_params_solved FROM gaiadr3.gaia_source WHERE "
         f"CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra}, {dec}, {radius / 3600.0})) = 1 "
         f"AND phot_g_mean_mag < {gmax}")
    t = Gaia.launch_job(q).get_results()
    out = []
    for r in t:
        g = {k.lower(): r[k] for k in t.colnames}
        pmerr = _f(g.get('pmra_error'))
        out.append(dict(source_id=str(g['source_id']), ra=float(g['ra']), dec=float(g['dec']),
                        pmra=_f(g['pmra']), pmdec=_f(g['pmdec']), G=float(g['phot_g_mean_mag']),
                        ra_err=_f(g.get('ra_error')), dec_err=_f(g.get('dec_error')),
                        pmra_err=pmerr, pmdec_err=_f(g.get('pmdec_error')),
                        pm_known=bool(pmerr > 0)))      # 2-parameter solutions have no proper motion
    return out


def gaia_sigma_px(s, dt_years, pm_prior_mas=10.0):
    """1-sigma position uncertainty (pixels, rms of the two axes) of a Gaia DR3 source propagated dt_years from the
    Gaia epoch: sqrt(pos_err^2 + (dt * pm_err)^2). A source without a measured proper motion (2-parameter solution:
    the code then places it at its Gaia position) gets an assumed pm_prior_mas mas/yr per axis instead. Sources
    without the error columns (tests, hand-made lists) contribute 0 (the floors in --pos-radius then apply)."""
    pm_known = s.get('pm_known', True)
    pe_ra, pe_de = (s.get('pmra_err', 0.0), s.get('pmdec_err', 0.0)) if pm_known else (pm_prior_mas, pm_prior_mas)
    v = 0.5 * ((s.get('ra_err', 0.0) ** 2 + (dt_years * pe_ra) ** 2) + (s.get('dec_err', 0.0) ** 2 + (dt_years * pe_de) ** 2))
    return float(math.sqrt(v) / 1000.0 / PIX_ARCSEC)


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



def _wls(A, y, w):
    """Weighted least squares; w = per-pixel weights (1/sigma). y: (npx,) or (npx, ncad)."""
    yw = y * w if y.ndim == 1 else y * w[:, None]
    c, *_ = np.linalg.lstsq(A * w[:, None], yw, rcond=None)
    return c


def cond_number(A, w=None):
    """Condition number of the (weighted) design matrix with unit-norm columns (scale-free: it measures how
    degenerate the PRF columns of close sources are)."""
    B = A if w is None else A * w[:, None]
    B = B / np.maximum(np.linalg.norm(B, axis=0), 1e-300)
    s = np.linalg.svd(B, compute_uv=False)
    return float(s[0] / max(s[-1], 1e-300))


class TPF:
    """One target pixel file prepared for fitting: good cadences, pixel weights, source positions, nominal
    global shift, (K2) per-cadence shifts."""

    def positions(self, sky=None, pixoff=None):
        """Pixel positions of all sources; sky = (nsrc, 2) offsets (east, north) in pixels applied on the sky,
        pixoff = (nsrc, 2) offsets in the detector frame."""
        ra, de = self.ra.copy(), self.de.copy()
        if sky is not None:
            sky = np.asarray(sky, float)
            de = de + sky[:, 1] * PIX_ARCSEC / 3600.0
            ra = ra + sky[:, 0] * PIX_ARCSEC / 3600.0 / np.cos(np.radians(de))
        xy = self.wcs.all_world2pix(np.c_[ra, de], 0)
        if pixoff is not None:
            xy = xy + np.asarray(pixoff, float)
        return np.asarray(xy, float)

    def model_imgs(self, dx, dy, pos, scale=(1.0, 1.0)):
        im = [prf_image(self.prf, self.ccd_cols, self.ccd_rows, self.col0 + pos[k, 0] + dx,
                        self.row0 + pos[k, 1] + dy, scale) for k in self.keep]
        if self.faint:
            im.append(sum(w * prf_image(self.prf, self.ccd_cols, self.ccd_rows, self.col0 + pos[k, 0] + dx,
                                        self.row0 + pos[k, 1] + dy, scale) for w, k in zip(self.fw, self.faint)))
        return np.array(im)

    def design(self, dx, dy, pos, scale=(1.0, 1.0)):
        return np.vstack(list(self.model_imgs(dx, dy, pos, scale)) + [np.ones(self.npx)]).T


def setup_tpf(fn, sources, args, cachedir):
    with fits.open(fn) as h:
        d = h[1].data
        hd0, hd1, hd2 = h[0].header, h[1].header, h[2].header
        flux = np.array(d['FLUX'], float)
        ferr = np.array(d['FLUX_ERR'], float) if 'FLUX_ERR' in d.names else np.full(flux.shape, np.nan)
        t = np.array(d['TIME'], float)
        q = np.array(d['QUALITY'], int)
        pc = np.c_[[np.array(d[c], float) if c in d.names else np.full(len(t), np.nan)
                    for c in ('POS_CORR1', 'POS_CORR2')]].T
        wcs = WCS(hd2)
        module, output = hd0.get('MODULE'), hd0.get('OUTPUT')
        col0, row0 = hd1['1CRV5P'], hd1['2CRV5P']
    n0, ny, nx = flux.shape
    fl2, fe2 = flux.reshape(n0, -1), ferr.reshape(n0, -1)
    # a pixel is usable if it is finite in >90 % of the cadences that could be used at all (finite time, quality 0):
    # Kepler Q16/Q17 TPFs have ~19 % fully NaN cadences, which made every pixel fail the old all-cadence test
    usable = np.isfinite(t) & (q == 0) & np.any(np.isfinite(fl2), axis=1)
    pix_ok = np.isfinite(fl2[usable]).mean(0) > 0.9 if usable.any() else np.zeros(fl2.shape[1], bool)
    good = np.isfinite(t) & (q == 0) & np.all(np.isfinite(fl2[:, pix_ok]), axis=1)
    if args.k2:
        good &= t > np.nanmin(t) + 0.5   # first half day of a campaign settles thermally
    tp = TPF()
    tp.fn, tp.k2 = fn, bool(args.k2)
    tp.t, tp.pix, tp.pc = t[good], fl2[good][:, pix_ok], pc[good]
    # pixel weights from FLUX_ERR (median over cadences); fall back to the median error if missing
    with np.errstate(all='ignore'):
        sig = np.nanmedian(fe2[good][:, pix_ok], axis=0) if good.any() else np.full(pix_ok.sum(), np.nan)
    okv = np.isfinite(sig) & (sig > 0)
    sig = np.where(okv, sig, np.median(sig[okv]) if okv.any() else 1.0)
    tp.w = (1.0 / sig) / np.median(1.0 / sig)
    tp.wcs, tp.nx, tp.ny, tp.col0, tp.row0 = wcs, nx, ny, col0, row0
    tp.module, tp.output = module, output
    jj, ii = np.mgrid[0:ny, 0:nx]
    tp.ccd_cols, tp.ccd_rows = (col0 + ii).ravel()[pix_ok], (row0 + jj).ravel()[pix_ok]
    tmid = 2010.0 + (np.nanmedian(tp.t) + 2454833.0 - 2455197.5) / 365.25
    dt = tmid - GAIA_EPOCH
    tp.ra = np.array([s['ra'] + s['pmra'] * dt / 3.6e6 / math.cos(math.radians(s['dec'])) for s in sources])
    tp.de = np.array([s['dec'] + s['pmdec'] * dt / 3.6e6 for s in sources])
    tp.pos = tp.positions()
    pos = tp.pos
    inside = (pos[:, 0] > -1.5) & (pos[:, 0] < nx + 0.5) & (pos[:, 1] > -1.5) & (pos[:, 1] < ny + 0.5)
    G0 = sources[0]['G']
    inc = set(getattr(args, 'include', []) or [])
    tp.keep = [k for k in range(len(sources)) if inside[k] and
               (k == 0 or sources[k]['G'] <= G0 + args.dgfree or sources[k]['source_id'] in inc)]
    tp.faint = [k for k in range(len(sources)) if inside[k] and k not in tp.keep]
    tp.fw = np.array([10 ** (-0.4 * (sources[k]['G'] - G0)) for k in tp.faint])
    tp.sources, tp.G0 = sources, G0
    tp.prf = load_prf(module, output, col0 + nx / 2, row0 + ny / 2, cachedir)
    tp.prf_dev = check_prf_norm(tp.prf, tol=getattr(args, 'prf_tol', 0.02))[0]
    tp.med = np.median(tp.pix, axis=0)
    tp.npx = tp.pix.shape[1]
    starts = (-1.5, -0.5, 0, 0.5, 1.5) if args.k2 else (-0.5, 0, 0.5)
    tp.dx, tp.dy, tp.c0, tp.rms = fit_global(tp, tp.pos, (1.0, 1.0), [(a, b) for a in starts for b in starts])
    tp.nk = len(tp.keep) + (1 if tp.faint else 0)
    tp._shifts = None
    return tp


def fit_global(tp, pos, scale, starts):
    """Common shift (dx, dy) of the model median image (flux ratios free, weighted)."""
    w, npx = tp.w, tp.npx

    def resid(p):
        A = tp.design(p[0], p[1], pos, scale)
        c = _wls(A, tp.med, w)
        return (A @ c - tp.med) * w
    best = None
    for s in starts:
        r = optimize.least_squares(resid, list(s), bounds=([-3, -3], [3, 3]))
        if best is None or r.cost < best.cost:
            best = r
    dx, dy = best.x
    A = tp.design(dx, dy, pos, scale)
    c0 = _wls(A, tp.med, w)
    rms = float(np.std((A @ c0 - tp.med)) / max(1e-9, np.median(tp.med)))
    return float(dx), float(dy), c0, rms


def measure_wcs_resid(tp, min_stars=3, iso_px=2.0, min_share=0.03, max_off=0.7):
    """Measured WCS + PRF-centroid residual of this TPF (pixels, rms per axis): each bright, isolated field star
    (own flux share >= min_share, no other fitted source within iso_px) gets a free position offset in the fit of
    the median image with all other sources held at their nominal positions; the scatter of those offsets about
    their mean (the mean is the common shift already fitted) is the residual. It includes the centroid noise, so it
    is an upper bound for a star of that brightness. Returns dict(sigma_px, n, offsets) or None if fewer than
    min_stars stars qualify (then only the floor applies)."""
    nk = len(tp.keep)
    share = tp.c0[:nk] / max(float(np.sum(tp.c0[:nk])), 1e-30)
    pos = tp.pos
    offs = []
    for j, k in enumerate(tp.keep):
        if share[j] < min_share:
            continue
        d = [math.hypot(*(pos[k] - pos[m])) for m in tp.keep if m != k]
        if d and min(d) < iso_px:
            continue

        def resid(o, k=k):
            p2 = pos.copy()
            p2[k] = p2[k] + o
            A = tp.design(tp.dx, tp.dy, p2)
            c = _wls(A, tp.med, tp.w)
            return (A @ c - tp.med) * tp.w
        try:
            r = optimize.least_squares(resid, [0.0, 0.0], bounds=([-max_off] * 2, [max_off] * 2), x_scale=0.1)
            offs.append(r.x)
        except Exception:
            continue
    if len(offs) < min_stars:
        return None
    o = np.array(offs)
    sd = np.sqrt(0.5 * np.sum(np.var(o, axis=0, ddof=1)))
    return dict(sigma_px=float(sd), n=int(len(o)), offsets=o.round(4).tolist())


def nominal_shifts(tp, args):
    """K2 per-cadence pointing shifts (nominal model), with the cadences of the signal windows (args.shift_mask)
    interpolated from POS_CORR / neighbouring cadences so the signal cannot be absorbed by the pointing."""
    if tp._shifts is not None:
        return tp._shifts
    t, w, npx = tp.t, tp.w, tp.npx
    gG = np.array([tp.sources[k]['G'] for k in tp.keep] + ([tp.G0] if tp.faint else []))
    cs = 10 ** (-0.4 * (gG - gG.min()))
    cs *= tp.c0[:-1].sum() / cs.sum()

    def mimg(sx, sy):
        return tp.model_imgs(tp.dx + sx, tp.dy + sy, tp.pos).T @ cs
    shifts = np.zeros((len(t), 2))
    prev = np.zeros(2)
    for i in range(len(t)):
        def r1(p, i=i):
            A = np.c_[mimg(p[0], p[1]), np.ones(npx)]
            c = _wls(A, tp.pix[i], w)
            return (A @ c - tp.pix[i]) * w
        rr = optimize.least_squares(r1, prev, bounds=([-3, -3], [3, 3]), x_scale=0.1, xtol=1e-6)
        shifts[i] = prev = rr.x
    msk = args.shift_mask(t) if getattr(args, 'shift_mask', None) else np.zeros(len(t), bool)
    if msk.any() and (~msk).sum() > 10:
        usepc = np.all(np.isfinite(tp.pc))
        for i in np.nonzero(msk)[0]:
            near = (~msk) & (np.abs(t - t[i]) < 1.0)
            if usepc and near.sum() > 20:
                X = np.c_[np.ones(near.sum()), tp.pc[near]]
                for j in (0, 1):
                    b, *_ = np.linalg.lstsq(X, shifts[near, j], rcond=None)
                    shifts[i, j] = np.r_[1.0, tp.pc[i]] @ b
            else:
                for j in (0, 1):
                    shifts[i, j] = np.interp(t[i], t[~msk], shifts[~msk, j])
    tp._shifts = (shifts, cs)
    return tp._shifts


def inject_pix(tp, args, sid, sig, off, scale):
    """Pixels with a signal sig(t) (e-/s) added through the PRF of source `sid`, rendered at the nominal position
    + off (px, detector frame) with PRF shape `scale` (an independently perturbed PRF), moving with the nominal
    pointing in K2 mode."""
    pix = tp.pix.copy()
    sids = [tp.sources[k]['source_id'] for k in tp.keep]
    if sid not in sids:
        return None
    k = tp.keep[sids.index(sid)]
    st = sig(tp.t)
    nz = np.nonzero(st)[0]
    if args.shift == 'percadence':
        shifts, _ = nominal_shifts(tp, args)
        for i in nz:
            pix[i] += st[i] * prf_image(tp.prf, tp.ccd_cols, tp.ccd_rows,
                                        tp.col0 + tp.pos[k, 0] + tp.dx + shifts[i, 0] + off[0],
                                        tp.row0 + tp.pos[k, 1] + tp.dy + shifts[i, 1] + off[1], scale)
    else:
        img = prf_image(tp.prf, tp.ccd_cols, tp.ccd_rows, tp.col0 + tp.pos[k, 0] + tp.dx + off[0],
                        tp.row0 + tp.pos[k, 1] + tp.dy + off[1], scale)
        pix += np.outer(st, img)
    return pix


def extract(tp, args, pos=None, scale=(1.0, 1.0), pix=None):
    """Per-source light curves with the model at source positions `pos` and PRF shape `scale` (nominal by default).
    The common shift is refitted to the median image for a perturbed model. Returns (t, lc, info)."""
    nominal = pos is None and tuple(scale) == (1.0, 1.0)
    pos = tp.pos if pos is None else pos
    pix = tp.pix if pix is None else pix
    w, npx, nk, t = tp.w, tp.npx, tp.nk, tp.t
    if nominal:
        dx, dy, c0, rms = tp.dx, tp.dy, tp.c0, tp.rms
    else:
        dx, dy, c0, rms = fit_global(tp, pos, scale, [(tp.dx, tp.dy)])
    if args.shift == 'percadence':
        shifts, cs = nominal_shifts(tp, args)
        coef = np.zeros((nk + 1, len(t)))
        for i in range(len(t)):
            A = tp.design(dx + shifts[i, 0], dy + shifts[i, 1], pos, scale)
            coef[:, i] = _wls(A, pix[i], w)
        A = tp.design(dx + shifts[len(t) // 2, 0], dy + shifts[len(t) // 2, 1], pos, scale)
        cond = cond_number(A, w)
        shift_rms = [float(np.std(shifts[:, 0])), float(np.std(shifts[:, 1]))]
        medflux = np.r_[cs, c0[-1]]
    else:
        eps = 0.02
        imgs = tp.model_imgs(dx, dy, pos, scale)
        Mx = (tp.model_imgs(dx + eps, dy, pos, scale).T @ c0[:-1] - tp.model_imgs(dx - eps, dy, pos, scale).T @ c0[:-1]) / (2 * eps)
        My = (tp.model_imgs(dx, dy + eps, pos, scale).T @ c0[:-1] - tp.model_imgs(dx, dy - eps, pos, scale).T @ c0[:-1]) / (2 * eps)
        A = np.vstack(list(imgs) + [np.ones(npx), Mx, My]).T
        cond = cond_number(A, w)
        # Pass 1: fluxes + background + jitter gradients per cadence; pass 2: jitter coefficients smoothed over
        # --hp days (pointing drift is slow; this removes any periodic part at the signal period), then fluxes +
        # background refitted with them fixed.
        coef = _wls(A, pix.T, w)
        wj = max(3, int(round(args.hp / np.median(np.diff(t)))) | 1)
        cx = ndimage.median_filter(coef[nk + 1], size=wj, mode='nearest')
        cy = ndimage.median_filter(coef[nk + 2], size=wj, mode='nearest')
        coef = _wls(A[:, :nk + 1], (pix - np.outer(cx, Mx) - np.outer(cy, My)).T, w)
        shift_rms = None
        medflux = c0
    sids = [tp.sources[k]['source_id'] for k in tp.keep]
    lc = {sid: coef[j] for j, sid in enumerate(sids)}
    info = dict(file=os.path.basename(tp.fn), module=int(tp.module), output=int(tp.output),
                shift=[float(dx), float(dy)], shift_rms=shift_rms, n_pix=int(npx), n_faint_fixed=len(tp.faint),
                faint_scale=float(medflux[nk - 1] / max(1e-9, medflux[0])) if tp.faint else None,
                rms_med_resid=float(rms), cond=cond, prf_lattice_dev=float(tp.prf_dev),
                n_cad=int(len(t)), sources_in_stamp=sids,
                med_flux={sid: float(medflux[j]) for j, sid in enumerate(sids)},
                sep_pix={sid: [float(pos[k, 0] - pos[tp.keep[0], 0]), float(pos[k, 1] - pos[tp.keep[0], 1])]
                         for sid, k in zip(sids, tp.keep)})
    return t, lc, info


def decorrelate(t, f, shifts, mask, slow=1.5):
    """K2: remove from one source's flux a quadratic function of the pointing shift (flux exchange from PRF
    mismatch follows the roll), fitted on cadences outside the signal windows (`mask`) after taking out a slow
    trend (running median over `slow` days, on the series with the windows filled by interpolation). The slow
    trend itself is left in: the transit estimator fits local baselines."""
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



# --------------------------------------------------------------------------------------------------------------
# estimators and their bootstraps
# --------------------------------------------------------------------------------------------------------------
def block_indices(n, L, rng):
    """One moving-block (circular) bootstrap index set of length n: blocks of L consecutive cadences."""
    L = int(max(1, min(L, n)))
    nb = int(math.ceil(n / L))
    starts = rng.integers(0, n, nb)
    return ((starts[:, None] + np.arange(L)[None, :]) % n).ravel()[:n]


def _design(tt, P, nharm):
    cols = [np.ones_like(tt)]
    for h in range(1, nharm + 1):
        ph = 2 * np.pi * h * tt / P
        cols += [np.cos(ph), np.sin(ph)]
    return np.vstack(cols).T


def harm_measure(t, F, P, hp, harm, idx_list, nharm=3):
    """Harmonic `harm` at period P in each light curve (dict sid -> flux): high-pass, 5-sigma clip, linear fit.
    Errors: moving-block RESIDUAL bootstrap. The resample index sets in idx_list (over the full cadence axis) are
    common to all sources, so the noise shared between close sources is preserved. coef* = coef + pinv(A) r*,
    with r* the resampled residuals of the fit (exact for a linear model).
    Returns {sid: dict(ab=(a,b), boots=(len(idx_list),2), var_iid=(va,vb), mf)}."""
    out = {}
    n = len(t)
    for sid, f in F.items():
        ok = np.isfinite(f)
        if ok.sum() < 100:
            continue
        y = np.full(n, np.nan)
        y[ok] = highpass(t[ok], f[ok], hp)
        med = np.nanmedian(y)
        mad = 1.4826 * np.nanmedian(np.abs(y - med))
        m = ok & (np.abs(y - med) < 5 * mad)
        A = _design(t[m], P, nharm)
        pinv = np.linalg.pinv(A)
        coef = pinv @ y[m]
        res = np.zeros(n)
        res[m] = y[m] - A @ coef
        s2 = float(np.sum(res[m] ** 2) / max(1, m.sum() - A.shape[1]))
        cov = s2 * pinv @ pinv.T
        ia, ib = 2 * harm - 1, 2 * harm
        boots = np.array([coef[[ia, ib]] + pinv[[ia, ib]] @ res[idx][m] for idx in idx_list]).reshape(len(idx_list), 2)
        out[sid] = dict(ab=np.array([coef[ia], coef[ib]]), boots=boots,
                        var_iid=np.array([cov[ia, ia], cov[ib, ib]]), mf=float(np.median(f)))
    return out


def event_plan(t, P, t0, dur):
    """Events (cycles) with enough in-transit and local out-of-transit cadences: list of (index in, index out, dt)."""
    dt = (t - t0 + 0.5 * P) % P - 0.5 * P
    ep = np.round((t - t0 - dt) / P).astype(int)
    plan = []
    for e in np.unique(ep):
        m = np.nonzero(ep == e)[0]
        a = np.abs(dt[m])
        i_in, i_out = m[a < 0.4 * dur], m[(a > 0.75 * dur) & (a < 2.5 * dur)]
        if len(i_in) < 2 or len(i_out) < 6:
            continue
        plan.append((i_in, i_out, dt))
    return plan


def event_depths(plan, f):
    """Per-event depth (in-transit mean against a straight line fitted to the event's local out-of-transit
    data) and its weight, for one source. Weights use ONE noise level per light curve (median over events of the
    out-of-transit residual variance, dof-corrected) times the event's own 1/n_in + 1/n_out: a per-event variance
    from ~10 cadences is so noisy that one event can carry >70 % of the weight (seen on EPIC 249716110), and
    the weighted mean then has a variance far above its quoted iid error. Returns arrays (ds, ws)."""
    ds, ws, var, nn = [], [], [], []
    for i_in, i_out, dt in plan:
        if not (np.all(np.isfinite(f[i_in])) and np.all(np.isfinite(f[i_out]))):
            ds.append(np.nan); var.append(np.nan); nn.append(1.0)
            continue
        cf = np.polyfit(dt[i_out], f[i_out], 1)
        r = f[i_out] - np.polyval(cf, dt[i_out])
        var.append(float(np.sum(r ** 2) / max(1, len(i_out) - 2)))
        nn.append(1.0 / len(i_in) + 1.0 / len(i_out))
        ds.append(np.polyval(cf, dt[i_in]).mean() - f[i_in].mean())
    ds, var, nn = np.array(ds), np.array(var), np.array(nn)
    g = np.isfinite(ds) & np.isfinite(var)
    if not g.any():
        return ds, np.zeros(len(ds))
    s2 = max(float(np.median(var[g])), 1e-18)
    ws = np.where(g, 1.0 / (s2 * nn), 0.0)
    return ds, ws


def transit_depth(t, f, P, t0, dur):
    """Legacy iid summary (weighted mean over events; error from the out-of-transit scatter). Kept for the
    per-TPF printout and comparison; the verdict uses the whole-event bootstrap."""
    ok = np.isfinite(f)
    t, f = t[ok], f[ok]
    plan = event_plan(t, P, t0, dur)
    if not plan:
        return None
    ds, ws = event_depths(plan, f)
    g = np.isfinite(ds) & (ws > 0)
    ds, ws = ds[g], ws[g]
    d = float(np.sum(ds * ws) / ws.sum())
    chi = float(np.sum((ds - d) ** 2 * ws) / max(1, len(ds) - 1))
    mf = float(np.median(f))
    return dict(depth_e=d, err_e=float(1 / math.sqrt(ws.sum()) * max(1.0, math.sqrt(chi))), n_ev=int(len(ds)),
                med_flux=mf, depth_ppm=1e6 * d / mf if mf > 0 else None)


def wmean(ds, ws, idx=None):
    if idx is not None:
        ds, ws = ds[idx], ws[idx]
    w = np.where(np.isfinite(ds), ws, 0.0)
    sw = w.sum()
    return float(np.sum(np.where(np.isfinite(ds), ds, 0.0) * w) / sw) if sw > 0 else float('nan')


# --------------------------------------------------------------------------------------------------------------
# ensemble design and verdict
# --------------------------------------------------------------------------------------------------------------
def make_draws(n, ids, target_id, radius, prf_sigma, seed):
    """n ensemble draws. Each non-target source gets a sky-frame offset (east, north px) with STRATIFIED direction and
    magnitude (uniform over a disc of `radius` px, so +-x, +-y and transverse directions are all covered);
    the PRF width gets independent x/y scale errors (sigma prf_sigma)."""
    rng = np.random.default_rng(seed)
    draws = [dict(sky={}, scale=None, seed=int(rng.integers(2 ** 31 - 1))) for _ in range(n)]
    for sid in ids:
        R = radius.get(sid, 0.0) if isinstance(radius, dict) else radius
        if sid == target_id:
            for d in draws:
                d['sky'][sid] = (0.0, 0.0)
            continue
        ang = (rng.permutation(n) + rng.random(n)) / n * 2 * np.pi
        rad = R * np.sqrt((rng.permutation(n) + rng.random(n)) / n)
        for j, d in enumerate(draws):
            d['sky'][sid] = (float(rad[j] * np.cos(ang[j])), float(rad[j] * np.sin(ang[j])))
    for d in draws:
        d['scale'] = tuple(float(np.clip(1 + prf_sigma * rng.standard_normal(), 0.8, 1.25)) for _ in range(2))
    return draws


def draw_positions(tp, draw, ids_all, tpf_radius, qi, rho=0.0):
    """Source pixel positions for one ensemble draw in one TPF: the draw's sky-frame offset (neighbours; the target
    defines the sky frame) + a detector-frame offset per TPF (uniform disc of tpf_radius px) for EVERY source,
    target included, with correlation rho between sources: offset_k = sqrt(rho) c + sqrt(1-rho) e_k, c shared by
    all sources of the TPF (a common WCS error: absorbed by the refitted common shift, which is why the target is
    moved too instead of being held fixed), e_k independent. rho=0 reproduces fully independent errors."""
    sky = np.array([draw['sky'][sid] for sid in ids_all])
    rng = np.random.default_rng([draw['seed'], qi])
    n = len(ids_all)
    r = tpf_radius * np.sqrt(rng.random(n + 1))
    th = 2 * np.pi * rng.random(n + 1)
    e = np.c_[r * np.cos(th), r * np.sin(th)]
    rho = float(np.clip(rho, 0.0, 1.0))
    pixoff = math.sqrt(rho) * e[n][None, :] + math.sqrt(1 - rho) * e[:n]
    return tp.positions(sky, pixoff)


def derive_radii(a, sources, ids_all, tid, tps):
    """Per-star position-error radii for the ensemble (uniform discs, so a radius is ~ nsig x the 1-sigma error).
      sky radius of neighbour k = max(--pos-radius, nsig * sqrt(g_k^2 + g_T^2)), g = Gaia DR3 position error
      propagated from the Gaia epoch (2016.0) to the farthest TPF epoch (pos error + dt * pm error; assumed pm
      prior when no pm was fitted);
      detector-frame radius per TPF = max(--tpf-pos-radius, nsig * w_q), w_q = WCS/PRF-centroid residual measured
      from the isolated field stars of that TPF (measure_wcs_resid); the current fixed values are the floors.
    tps = list of (qi, tp). Returns dict(sky, tpf, info)."""
    nsig = getattr(a, 'nsig', 2.5)
    pm_prior = getattr(a, 'pm_prior_mas', 10.0)
    dt = max([abs(2010.0 + (np.nanmedian(tp.t) + 2454833.0 - 2455197.5) / 365.25 - GAIA_EPOCH) for _, tp in tps] or [0.0])
    g = {s['source_id']: gaia_sigma_px(s, dt, pm_prior) for s in sources}
    sky = {}
    for sid in ids_all:
        sky[sid] = 0.0 if sid == tid else max(a.pos_radius, nsig * math.hypot(g[sid], g[tid]))
    tpf, wq = {}, {}
    for qi, tp in tps:
        w = None
        if not getattr(a, 'fixed_radii', False):
            try:
                w = measure_wcs_resid(tp)
            except Exception as e:
                print('WCS residual failed for TPF %d: %r' % (qi, e), flush=True)
        wq[qi] = w
        tpf[qi] = max(a.tpf_pos_radius, nsig * w['sigma_px']) if w else a.tpf_pos_radius
    if getattr(a, 'fixed_radii', False):
        sky = {sid: (0.0 if sid == tid else a.pos_radius) for sid in ids_all}
    wvals = [w['sigma_px'] for w in wq.values() if w]
    info = dict(nsig=nsig, dt_years_max=float(dt), gaia_sigma_px={k: float(v) for k, v in g.items() if k in sky},
                sky_radius_px={k: float(v) for k, v in sky.items()}, floor_sky_px=a.pos_radius,
                floor_tpf_px=a.tpf_pos_radius, wcs_resid_px_per_tpf={str(q): (w['sigma_px'] if w else None) for q, w in wq.items()},
                wcs_resid_px_median=float(np.median(wvals)) if wvals else None,
                wcs_stars_per_tpf={str(q): (w['n'] if w else 0) for q, w in wq.items()},
                tpf_radius_px={str(q): float(v) for q, v in tpf.items()},
                tpf_radius_px_median=float(np.median(list(tpf.values()))) if tpf else None,
                wcs_corr=getattr(a, 'wcs_corr', 0.5), fixed_radii=bool(getattr(a, 'fixed_radii', False)))
    return dict(sky=sky, tpf=tpf, info=info)


def verdict_from_draws(S, ids, target_id, cl=0.95, zmin=3.0, z_floor_err=None, small=None, cap=None):
    """S: dict sid -> array (D,) of signed signal in each draw (position/PRF/noise ensemble).
    Winner of a draw = source with the largest signal. A host is called only if it wins >= cl of the draws AND
    its mean signal is >= zmin x max(ensemble sigma, z_floor_err[sid]). cap[sid] = the most signal the source can
    physically carry (its own flux: a dip cannot be deeper than 100 %); a draw in which a source's signal exceeds
    its cap does not count that source as a candidate winner (this keeps an unconstrained faint source in a crowded
    stamp, whose noise is +-thousands of e-/s, from 'winning' by chance). Returns a dict."""
    ids = [s for s in ids if s in S]
    fin = np.all([np.isfinite(S[s]) for s in ids], axis=0)           # one common mask: a NaN draw is dropped for everyone
    if small is not None:
        small = np.asarray(small)[fin] if len(small) == len(fin) else small
    S = {s: np.asarray(S[s])[fin] for s in ids}
    M = np.array([S[s] for s in ids])
    if M.ndim < 2 or M.shape[1] == 0:
        return dict(frac_win={}, n_draws=0, verdict='INCONCLUSIVE', best=None, best_frac=0.0, z=0.0, cl=cl, zmin=zmin)
    Me = M.copy()
    if cap:
        for j, sid in enumerate(ids):
            if sid in cap:
                Me[j, M[j] > max(cap[sid], 0.0)] = -np.inf
    none = np.all(~np.isfinite(Me), axis=0)
    win = np.where(none, -1, np.argmax(Me, axis=0))
    frac = {s: float(np.mean(win == j)) for j, s in enumerate(ids)}
    res = dict(frac_win=frac, n_draws=int(M.shape[1]), frac_no_eligible=float(np.mean(none)))
    if small is not None and small.any():
        res['frac_win_small_offsets'] = {s: float(np.mean(win[small] == j)) for j, s in enumerate(ids)}
        res['n_small'] = int(small.sum())
    best = max(frac, key=frac.get)
    sd = float(np.std(S[best])) if len(S[best]) > 1 else float('nan')
    fl = (z_floor_err or {}).get(best) or 0.0
    z = float(np.mean(S[best]) / max(sd, fl, 1e-30))
    res.update(best=best, best_frac=frac[best], z=z, cl=cl, zmin=zmin)
    if frac[best] >= cl and z >= zmin:
        res['verdict'] = 'ON TARGET' if best == target_id else 'NEIGHBOUR ' + best
    else:
        res['verdict'] = 'INCONCLUSIVE'
    return res


# --------------------------------------------------------------------------------------------------------------
# analysis driver
# --------------------------------------------------------------------------------------------------------------
def _pct(v):
    v = np.asarray(v, float)
    v = v[np.isfinite(v)]
    if not len(v):
        return None
    p = np.percentile(v, [5, 16, 50, 84, 95])
    return dict(p05=float(p[0]), p16=float(p[1]), p50=float(p[2]), p84=float(p[3]), p95=float(p[4]),
                abs_p95=float(np.percentile(np.abs(v), 95)), n=int(len(v)))


def _post(tp, a, t, lc):
    """K2 transit mode: decorrelate each light curve against the nominal pointing shifts."""
    if a.mode == 'transit' and a.shift == 'percadence':
        sh = nominal_shifts(tp, a)[0]
        return {k: decorrelate(t, v, sh, a.shift_mask(t)) for k, v in lc.items()}
    return lc


def pass1(a, sources, fn, qi, ids_all, draws, cachedir, ctx, tp=None):
    """Nominal fit + bootstrap + ensemble draws for one TPF."""
    tid = ids_all[0]
    tp = tp or setup_tpf(fn, sources, a, cachedir)
    t, lc, info = extract(tp, a)
    lc = _post(tp, a, t, lc)
    n = len(t)
    dtc = float(np.median(np.diff(t)))
    L = max(3, int(round(a.block_days / dtc)))
    rec = dict(qi=qi, tp=tp, t=t, lc=lc, info=info, conds=[info['cond']], rms=[info['rms_med_resid']],
               kflux=float(np.median(lc[tid])) if tid in lc else float('nan'), draws=[None] * len(draws))
    rng = np.random.default_rng([a.seed, qi, 1])
    if a.mode == 'harmonic':
        rec['nom'] = harm_measure(t, lc, ctx['P'], a.hp, a.harm, [block_indices(n, L, rng) for _ in range(a.boot)])
    else:
        rec['plan'] = event_plan(t, ctx['P'], ctx['t0'], ctx['dur'])
        rec['nom'] = {sid: event_depths(rec['plan'], f) for sid, f in lc.items()}
        rec['off'] = []
        for j in range(ctx['n_off']):
            pl = event_plan(t, ctx['P'], ctx['t0'] + ctx['off_frac'][j] * ctx['P'], ctx['dur'])
            rec['off'].append((pl, {sid: event_depths(pl, f) for sid, f in lc.items()}))
    for d, draw in enumerate(draws):
        try:
            pos = draw_positions(tp, draw, ids_all, ctx.get('tpf_r', {}).get(qi, a.tpf_pos_radius), qi,
                                 getattr(a, 'wcs_corr', 0.5))
            td, lcd, infod = extract(tp, a, pos, draw['scale'])
            lcd = _post(tp, a, td, lcd)
            rec['conds'].append(infod['cond'])
            rec['rms'].append(infod['rms_med_resid'])
            if a.mode == 'harmonic':
                r = np.random.default_rng([a.seed, qi, d, 2])
                m = harm_measure(td, lcd, ctx['P'], a.hp, a.harm, [block_indices(n, L, r)])
                rec['draws'][d] = {sid: v['boots'][0] for sid, v in m.items()}
            else:
                rec['draws'][d] = {sid: event_depths(rec['plan'], f) for sid, f in lcd.items()}
        except Exception as e:
            print('draw %d TPF %s failed: %r' % (d, os.path.basename(fn), e), flush=True)
    print('pass1 done', os.path.basename(fn), 'cond %.1f' % rec['conds'][0], flush=True)
    return rec


def _comb_weights(recs, sid, kap):
    """Per-TPF weights for the e-/s average of harmonic (a, b): kappa^2 / bootstrap variance."""
    W = {}
    for r in recs:
        v = r['nom'].get(sid)
        if v is None:
            continue
        va = max(np.var(v['boots'][:, 0], ddof=1), 0.25 * v['var_iid'][0], 1e-30)
        vb = max(np.var(v['boots'][:, 1], ddof=1), 0.25 * v['var_iid'][1], 1e-30)
        W[r['qi']] = (kap[r['qi']] ** 2 / va, kap[r['qi']] ** 2 / vb, kap[r['qi']] ** 2 / max(v['var_iid'][0], 1e-30),
                      kap[r['qi']] ** 2 / max(v['var_iid'][1], 1e-30))
    return W


def _avg_ab(ab_by_q, W, kap, which=0):
    na = nb = da = db = 0.0
    for q, ab in ab_by_q.items():
        if q not in W:
            continue
        wa, wb = W[q][2 * which], W[q][2 * which + 1]
        na += wa * ab[0] / kap[q]; da += wa
        nb += wb * ab[1] / kap[q]; db += wb
    if da == 0 or db == 0:
        return None
    return np.array([na / da, nb / db]), da, db


def combine_harmonic(a, recs, draws, ids_all, cands, ctx):
    tid = ids_all[0]
    kf = {r['qi']: r['kflux'] for r in recs}
    ref = np.nanmedian(list(kf.values()))
    kap = {q: (v / ref if np.isfinite(v) and v > 0 and ref > 0 else 1.0) for q, v in kf.items()}
    comb, Wd = {}, {}
    byq = {r['qi']: r for r in recs}
    sids = sorted({s for r in recs for s in r['nom']})
    for sid in sids:
        W = _comb_weights(recs, sid, kap)
        Wd[sid] = W
        nom = {q: byq[q]['nom'][sid]['ab'] for q in W}
        r0 = _avg_ab(nom, W, kap)
        if r0 is None:
            continue
        ab, da, db = r0
        # noise-only bootstrap of the combined (a, b): independent bootstrap sample per TPF
        B = min(len(byq[q]['nom'][sid]['boots']) for q in W)
        bb = np.array([_avg_ab({q: byq[q]['nom'][sid]['boots'][b] for q in W}, W, kap)[0] for b in range(B)])
        amps = np.hypot(bb[:, 0], bb[:, 1])
        ri = _avg_ab(nom, W, kap, which=1)
        amp = float(np.hypot(*ab))
        e_iid = float(math.sqrt((ab[0] ** 2 / ri[1] + ab[1] ** 2 / ri[2]) / max(amp ** 2, 1e-30))) if amp > 0 else float(1 / math.sqrt(ri[1]))
        chi = 1.0
        if len(W) > 1:       # empirical between-TPF scatter of the (kappa-scaled) cosine / sine parts
            c = [sum(W[q][0] * (nom[q][0] / kap[q] - ab[0]) ** 2 for q in W) / (len(W) - 1),
                 sum(W[q][1] * (nom[q][1] / kap[q] - ab[1]) ** 2 for q in W) / (len(W) - 1)]
            chi = float(max(1.0, np.mean(c)))
        mf = float(np.median([byq[q]['nom'][sid]['mf'] / kap[q] for q in W]))
        e_boot = float(np.std(amps, ddof=1)) * math.sqrt(chi)
        comb[sid] = dict(amp_e=amp, a_e=float(ab[0]), b_e=float(ab[1]), err_e=e_boot, err_e_iid=e_iid,
                         snr_e=amp / e_boot if e_boot > 0 else None, chi_between_tpf=chi, n_tpf=len(W),
                         amp_ppm=1e6 * amp / mf if mf > 0 else None, err_ppm=1e6 * e_boot / mf if mf > 0 else None,
                         med_flux=mf, noise_boots=bb)
    cs = [c for c in cands if c in comb]
    SA = sum(comb[c]['a_e'] for c in cs)
    SB = sum(comb[c]['b_e'] for c in cs)
    phi = math.atan2(SB, SA)
    if math.hypot(SA, SB) < 0.3 * sum(math.hypot(comb[c]['a_e'], comb[c]['b_e']) for c in cs):
        # cancelling / anti-phase candidates: the summed phase is ill-defined, use the strongest source's phase
        cb = max(cs, key=lambda c: math.hypot(comb[c]['a_e'], comb[c]['b_e']))
        phi = math.atan2(comb[cb]['b_e'], comb[cb]['a_e'])
    sgn = lambda A, B: A * math.cos(phi) + B * math.sin(phi)
    S_noise = {c: np.array([sgn(x, y) for x, y in comb[c]['noise_boots']]) for c in cs}
    S_ens = {}
    for c in cs:
        vals = []
        for d in range(len(draws)):
            abq = {r['qi']: r['draws'][d][c] for r in recs if r['draws'][d] is not None and c in r['draws'][d]}
            if set(abq) != set(Wd[c]):         # a TPF failed for this draw: the draw is not comparable, drop it
                vals.append(np.nan)
                continue
            res = _avg_ab(abq, Wd[c], kap)
            vals.append(sgn(*res[0]) if res else np.nan)
        S_ens[c] = np.array(vals)
    return comb, kap, Wd, phi, S_noise, S_ens, float(math.hypot(SA, SB))


def combine_transit(a, recs, draws, ids_all, cands, ctx):
    tid = ids_all[0]
    sids = sorted({s for r in recs for s in r['nom']})
    ne = [len(r['plan']) for r in recs]
    NE = sum(ne)
    if NE == 0:
        raise RuntimeError('no transit events with enough in/out-of-transit cadences')
    off = np.cumsum([0] + ne)

    def pool(getter):
        D = {s: np.full(NE, np.nan) for s in sids}
        Wt = {s: np.zeros(NE) for s in sids}
        for r, o in zip(recs, off):
            for s, v in getter(r).items():
                if v is None or len(v[0]) == 0:
                    continue
                D[s][o:o + len(v[0])] = v[0]
                Wt[s][o:o + len(v[0])] = v[1]
        return D, Wt
    Dn, Wn = pool(lambda r: r['nom'])
    rng = np.random.default_rng([a.seed, 99])
    comb = {}
    boots = {s: [] for s in sids}
    for b in range(a.boot):
        idx = rng.integers(0, NE, NE)
        for s in sids:
            boots[s].append(wmean(Dn[s], Wn[s], idx))
    # off-phase empirical error (red noise): weighted-mean depth at ephemerides away from the signal
    offd = {s: [] for s in sids}
    for j in range(ctx['n_off']):
        pl_n = [len(r['off'][j][0]) for r in recs]
        o2 = np.cumsum([0] + pl_n)
        N2 = sum(pl_n)
        for s in sids:
            dd, ww = np.full(N2, np.nan), np.zeros(N2)
            for r, o, n in zip(recs, o2, pl_n):
                v = r['off'][j][1].get(s)
                if v is not None and n:
                    dd[o:o + n], ww[o:o + n] = v
            if N2:
                offd[s].append(wmean(dd, ww))
    for s in sids:
        g = np.isfinite(Dn[s]) & (Wn[s] > 0)
        if not g.any():
            continue
        d0 = wmean(Dn[s], Wn[s])
        chi = float(np.sum((Dn[s][g] - d0) ** 2 * Wn[s][g]) / max(1, g.sum() - 1))
        mf = float(np.median([np.median(r['lc'][s]) for r in recs if s in r['lc']]))
        eb = float(np.nanstd(boots[s], ddof=1))
        eo = float(np.nanstd(offd[s], ddof=1)) if len([x for x in offd[s] if np.isfinite(x)]) >= 4 else None
        comb[s] = dict(depth_e=d0, err_e=eb, err_e_iid=float(1 / math.sqrt(Wn[s][g].sum()) * max(1.0, math.sqrt(chi))),
                       err_offphase=eo, n_off=len(offd[s]), n_events=int(g.sum()),
                       snr_e=d0 / max(eb, eo or 0.0, 1e-30), depth_ppm=1e6 * d0 / mf if mf > 0 else None, med_flux=mf,
                       noise_boots=np.array(boots[s]))
    cs = [c for c in cands if c in comb]
    S_noise = {c: comb[c]['noise_boots'] for c in cs}
    S_ens = {c: [] for c in cs}
    for d in range(len(draws)):
        rr = np.random.default_rng([a.seed, 98, d])
        idx = rr.integers(0, NE, NE)
        ok = all(r['draws'][d] is not None for r in recs)
        for c in cs:
            if not ok:
                S_ens[c].append(np.nan)
                continue
            dd, ww = np.full(NE, np.nan), np.zeros(NE)
            for r, o in zip(recs, off):
                v = r['draws'][d].get(c)
                if v is not None and len(v[0]):
                    dd[o:o + len(v[0])], ww[o:o + len(v[0])] = v
            S_ens[c].append(wmean(dd, ww, idx))
    S_ens = {c: np.array(v) for c, v in S_ens.items()}
    return comb, None, None, None, S_noise, S_ens, float(sum(max(comb[c]['depth_e'], 0.0) for c in cs))


def run_injections(a, recs, ids_all, cands, comb, kap, Wd, tot, ctx, host=None):
    """Independent-PRF injections: positions off by m in 8 sky directions (m = 0.05, 0.1, 0.2 px), PRF width
    scale errors, amplitude 1-2 x max(measured, 3 sigma), recovered with the nominal model and baseline-subtracted
    (the same measurement on the un-injected light curves)."""
    tid = ids_all[0]
    rng = np.random.default_rng([a.seed, 5])
    first = recs[0]['info']['sources_in_stamp']
    others = [s for s in cands if s != tid and s in first][:2] + [s for s in a.include if s in first and s not in cands]
    inj_ids = [tid] + [s for s in ([host] if host and host in first else []) + others if s != tid]
    inj_ids = list(dict.fromkeys(inj_ids))
    mags = [0.05, 0.10, 0.20]
    trials = []
    for sid in inj_ids:
        for j in range(a.ninj):
            trials.append(dict(sid=sid, theta=2 * math.pi * (j % 8) / 8, m=mags[(j // 8) % 3],
                               scale=(float(np.clip(1 + a.inj_prf_sigma * rng.standard_normal(), 0.8, 1.25)),
                                      float(np.clip(1 + a.inj_prf_sigma * rng.standard_normal(), 0.8, 1.25))),
                               alpha=float(rng.uniform(1.0, 2.0))))
    err_t = comb[tid]['err_e'] if tid in comb else 1.0
    base_amp = max(tot, 3.0 * err_t)
    for tr in trials:
        tr['amp'] = tr['alpha'] * base_amp
    byq = {r['qi']: r for r in recs}
    P, Pi, t0, dur = ctx['P'], ctx['Pi'], ctx['t0'], ctx['dur']
    res = [dict() for _ in trials]          # per trial: {recovering sid: per-q delta}
    for r in recs:
        tp, t, lc = r['tp'], r['t'], r['lc']
        n = len(t)
        sids_q = r['info']['sources_in_stamp']
        if a.mode == 'harmonic':
            base = harm_measure(t, lc, Pi, a.hp, 1, [])
        else:
            tsh = t0 + 0.37 * P
            plan_i = event_plan(t, P, tsh, dur)
            base = {s: event_depths(plan_i, f) for s, f in lc.items()}
        for ti, tr in enumerate(trials):
            if tr['sid'] not in sids_q:
                continue
            k = tp.keep[sids_q.index(tr['sid'])]
            skyarr = np.zeros((len(ids_all), 2))
            skyarr[k] = (tr['m'] * math.cos(tr['theta']), tr['m'] * math.sin(tr['theta']))
            off = tp.positions(skyarr)[k] - tp.pos[k]
            amp_q = tr['amp'] * (kap[r['qi']] if a.mode == 'harmonic' else 1.0)
            if a.mode == 'harmonic':
                sig = lambda tt, A=amp_q: A * np.cos(2 * np.pi * tt / Pi)
            else:
                sig = lambda tt, A=amp_q: np.where(
                    np.abs((tt - tsh + 0.5 * P) % P - 0.5 * P) < 0.5 * dur, -A, 0.0)
            try:
                pix = inject_pix(tp, a, tr['sid'], sig, off, tr['scale'])
                ti_, lci, _ = extract(tp, a, pix=pix)
                lci = _post(tp, a, ti_, lci)
                if a.mode == 'harmonic':
                    m = harm_measure(ti_, lci, Pi, a.hp, 1, [])
                    res[ti][r['qi']] = {s: m[s]['ab'] - base[s]['ab'] for s in m if s in base}
                else:
                    res[ti][r['qi']] = {s: (event_depths(plan_i, f), base[s]) for s, f in lci.items() if s in base}
            except Exception as e:
                print('injection failed', os.path.basename(tp.fn), tr['sid'], repr(e), flush=True)
    def recovered(tr, rs, s):
        if a.mode == 'harmonic':
            d = {q: v[s] for q, v in rs.items() if s in v}
            Wq = Wd.get(s, {})
            num = sum(Wq[q][0] * d[q][0] / kap[q] for q in d if q in Wq)
            den = sum(Wq[q][0] for q in d if q in Wq)
            return num / den / tr['amp'] if den > 0 else np.nan
        ni = nb = den = 0.0
        for q, v in rs.items():
            if s not in v:
                continue
            (ds_i, ws_i), (ds_b, ws_b) = v[s]
            g = np.isfinite(ds_i) & np.isfinite(ds_b) & (ws_b > 0)
            ni += np.sum(ds_i[g] * ws_b[g]); nb += np.sum(ds_b[g] * ws_b[g]); den += ws_b[g].sum()
        return (ni - nb) / den / tr['amp'] if den > 0 else np.nan

    leak = {}
    for tr, rs in zip(trials, res):
        if not rs:
            continue
        selfrec = recovered(tr, rs, tr['sid'])
        for s in cands + [x for x in a.include if x not in cands]:
            frac = recovered(tr, rs, s)
            norm = frac / selfrec if (np.isfinite(selfrec) and selfrec > 0.3) else np.nan
            leak.setdefault(tr['sid'], {}).setdefault(s, []).append((frac, tr['m'], norm, selfrec))
    out = {}
    for si, d in leak.items():
        out[si] = {}
        for s, lst in d.items():
            fr = [x[0] for x in lst]
            valid = [x for x in lst if np.isfinite(x[3]) and x[3] > 0.3 and np.isfinite(x[2])]
            out[si][s] = dict(all=_pct(fr), m_le_0p1=_pct([x[0] for x in lst if x[1] <= 0.1]),
                              m_0p2=_pct([x[0] for x in lst if x[1] > 0.1]),
                              per_unit_recovered=_pct([x[2] for x in lst]),
                              n_trials=len(lst), n_valid=len(valid),
                              # a trial is 'misattributed' when the other source recovers at least as much of the
                              # injected signal as the injected source itself (it would win the host call)
                              flip_frac=(float(np.mean([x[2] >= 1.0 for x in valid])) if valid else None),
                              median_norm=(float(np.median([x[2] for x in valid])) if valid else None))
    return out, dict(base_amp=base_amp, n_trials=len(trials), ids=inj_ids)


def leakage_veto(leak, host, cands, flip_max=0.05, med_max=0.25, min_valid=8, min_valid_frac=0.5):
    """Injection-leakage veto on a host call. Uses the injections INTO the called host: for every other candidate s,
      * flip_frac  = fraction of (recovered) injections in which s recovers >= as much signal as the host itself
                     (the injected signal would have been attributed to s) must be <= flip_max (default 5 %);
      * median_norm = median recovered fraction at s, relative to the host's own recovery, must be <= med_max (25 %).
    Also vetoes if the injected signal is recovered at the host in too few trials (< min_valid trials, or <
    min_valid_frac of those run): the injections then say nothing about leakage. Returns (veto, [reasons])."""
    reasons = []
    d = (leak or {}).get(host)
    if not d:
        return True, ['no injections into the host were recovered (cannot vet leakage)']
    for s, v in d.items():
        if s == host or s not in cands:
            continue
        nv, nt = v.get('n_valid', 0), max(1, v.get('n_trials', 0))
        if nv < min_valid or nv / nt < min_valid_frac:
            reasons.append('injection into host recovered in only %d of %d trials (%s)' % (nv, nt, s))
            continue
        if v['flip_frac'] is not None and v['flip_frac'] > flip_max:
            reasons.append('injected host signal attributed to %s in %.0f%% of injections (> %.0f%%)' % (
                s, 100 * v['flip_frac'], 100 * flip_max))
        if v['median_norm'] is not None and v['median_norm'] > med_max:
            reasons.append('median leakage into %s is %.0f%% of the host recovery (> %.0f%%)' % (
                s, 100 * v['median_norm'], 100 * med_max))
    return bool(reasons), reasons


def apply_vetoes(ens, comb, leak, mode, a, injected):
    """Final verdict = ensemble verdict, downgraded to INCONCLUSIVE by (a) too few independent transit events for
    the whole-event bootstrap, (b) injection leakage (leakage_veto). Only a called host can be vetoed."""
    ens['verdict_ensemble'] = ens['verdict']
    ens['vetoes'], ens['caveats'] = [], []
    if ens['verdict'] == 'INCONCLUSIVE':
        ens['injection_vetted'] = bool(injected)
        return ens
    host = ens['best']
    if mode == 'transit':
        ne = comb.get(host, {}).get('n_events', 0)
        ens['n_events_host'] = ne
        if ne < getattr(a, 'min_events', 4):
            ens['vetoes'].append('few events (%d < %d): whole-event bootstrap unstable' % (ne, getattr(a, 'min_events', 4)))
        if comb.get(host, {}).get('err_offphase') is None:
            ens['caveats'].append('off-phase error unavailable (fewer than 4 usable off-phase ephemerides)')
    if injected:
        veto, why = leakage_veto(leak, host, set(comb), getattr(a, 'leak_flip_max', 0.05), getattr(a, 'leak_median_max', 0.25))
        ens['vetoes'] += why
    else:
        ens['caveats'].append('NOT injection-vetted (--noinject)')
    ens['injection_vetted'] = bool(injected)
    if ens['vetoes']:
        ens['verdict'] = 'INCONCLUSIVE'
    return ens


def analyze(a, sources, tpfs, cachedir):
    ids_all = [s['source_id'] for s in sources]
    tid = ids_all[0]
    P = a.period
    ctx = dict(P=P, Pi=(a.inject_period or 1.2345 * P), t0=None, dur=None, n_off=0, off_frac=[])
    if a.mode == 'transit':
        t0 = a.t0_mjd - 54832.5          # MJD -> BKJD
        dur = a.dur_h / 24.0
        ctx.update(t0=t0, dur=dur)

        def _win(tt, tc):
            return np.abs((tt - tc + 0.5 * P) % P - 0.5 * P) < 0.75 * dur
        a.shift_mask = lambda tt: _win(tt, t0) | _win(tt, t0 + 0.37 * P)
        # off-phase ephemerides, >= 3 durations from the signal and from each other
        nmax = int(P / (3.0 * dur)) - 1
        if nmax >= 4:
            n_off = min(12, nmax)
            fr = (np.arange(n_off) + 0.5) / n_off
            fr = [f for f in fr if min(abs(f), abs(1 - f)) > 2.0 * dur / P and abs(f - 0.37) > 2.0 * dur / P]
            ctx.update(n_off=len(fr), off_frac=fr)
    tps, errs = [], []
    for qi, fn in enumerate(sorted(tpfs)):
        try:
            tps.append((qi, fn, setup_tpf(fn, sources, a, cachedir)))
        except Exception as e:
            import traceback
            traceback.print_exc()
            errs.append(dict(file=os.path.basename(fn), error=repr(e)[:300]))
    radii = derive_radii(a, sources, ids_all, tid, [(qi, tp) for qi, _, tp in tps])
    ctx['tpf_r'] = radii['tpf']
    print('RADII', json.dumps(radii['info'], default=float), flush=True)
    draws = make_draws(a.ens, ids_all, tid, radii['sky'], a.prf_sigma, a.seed)
    recs = []
    for qi, fn, tp in tps:
        try:
            recs.append(pass1(a, sources, fn, qi, ids_all, draws, cachedir, ctx, tp=tp))
        except Exception as e:
            import traceback
            traceback.print_exc()
            errs.append(dict(file=os.path.basename(fn), error=repr(e)[:300]))
    if not recs:
        return dict(target=a.target, error='no TPF processed', per_tpf=errs)
    present = {s for r in recs for s in r['info']['sources_in_stamp']}
    s0 = sources[0]

    def sep(s):
        return 3600 * math.hypot((s['ra'] - s0['ra']) * math.cos(math.radians(s0['dec'])), s['dec'] - s0['dec'])
    cands = [s['source_id'] for s in sources if s['source_id'] in present and
             (s['source_id'] == tid or sep(s) <= a.cand_arcsec or s['source_id'] in a.include or
              s['source_id'] == getattr(a, 'target_gaia', None))]
    label_id = getattr(a, 'target_gaia', None) or tid
    comb_f = combine_harmonic if a.mode == 'harmonic' else combine_transit
    comb, kap, Wd, phi, S_noise, S_ens, tot = comb_f(a, recs, draws, ids_all, cands, ctx)
    cs = [c for c in cands if c in comb]
    # draws with a usable value for every candidate
    okd = np.all([np.isfinite(S_ens[c]) for c in cs], axis=0)
    mmax = np.array([max([math.hypot(*draws[d]['sky'][c]) for c in cs if c != tid] or [0.0]) for d in range(len(draws))])
    floors = {c: (max(comb[c].get('err_offphase') or 0.0, 0.0) if a.mode == 'transit' else 0.0) for c in cs}
    caps = {c: float(comb[c]['med_flux']) for c in cs}
    ens = verdict_from_draws({c: S_ens[c][okd] for c in cs}, cs, label_id, a.cl, a.zmin, floors, (mmax <= 0.1)[okd], caps)
    noise_only = verdict_from_draws({c: S_noise[c] for c in cs}, cs, label_id, a.cl, a.zmin, floors, None, caps)
    ens['n_draws_ok'] = int(okd.sum())
    ens['noise_only'] = noise_only
    ens['signal_mean'] = {c: float(np.mean(S_ens[c][okd])) for c in cs}
    ens['signal_sd'] = {c: float(np.std(S_ens[c][okd])) for c in cs}
    ens['target_label_id'] = label_id
    ens['pos_radius_px'] = a.pos_radius
    ens['tpf_pos_radius_px'] = a.tpf_pos_radius
    ens['radii'] = radii['info']
    ens['prf_sigma'] = a.prf_sigma
    ens['ref_phase_rad'] = phi
    conds = [c for r in recs for c in r['conds'][1:]]
    cond = dict(nominal_per_tpf=[float(r['conds'][0]) for r in recs],
                ens_median=float(np.median(conds)) if conds else None, ens_max=float(np.max(conds)) if conds else None)
    leak, linfo = ({}, {})
    injected = not a.noinject and a.ninj > 0
    if injected:        # injections run BEFORE the verdict is final: leakage can veto a host call
        leak, linfo = run_injections(a, recs, ids_all, cands, comb, kap, Wd, tot, ctx,
                                     host=ens['best'] if ens['verdict'] != 'INCONCLUSIVE' else None)
    apply_vetoes(ens, comb, leak, a.mode, a, injected)
    prf_dev = float(max(r['tp'].prf_dev for r in recs))
    per_q = []
    for r in recs:
        i = dict(r['info'])
        i['cond_ens'] = [float(x) for x in r['conds'][1:]]
        i['rms_med_resid_ens_median'] = float(np.median(r['rms'][1:])) if len(r['rms']) > 1 else None
        per_q.append(i)
    per_q += errs
    comb_out = {k: {kk: vv for kk, vv in v.items() if kk != 'noise_boots'} for k, v in comb.items()}
    srcs = [dict(s, sep_arcsec=sep(s)) for s in sources[:10]]
    return dict(target=a.target, mode=a.mode, period=P, version='v3-mai2b', sources=srcs, candidates=cs,
                combined=comb_out, ensemble=ens, condition_number=cond, prf_lattice_max_dev=prf_dev,
                leakage=leak, injection_info=linfo, per_tpf=per_q,
                args={k: v for k, v in vars(a).items() if isinstance(v, (int, float, str, bool, list)) or v is None})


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
    ap.add_argument('--tpfs', nargs='*', default=[])
    # v2 (MAI-2 gate)
    ap.add_argument('--ens', type=int, default=100, help='ensemble draws (position + PRF + noise)')
    ap.add_argument('--pos-radius', type=float, default=0.2, help='FLOOR of the sky-frame offset radius of each non-target source, px (raised per star from Gaia errors)')
    ap.add_argument('--tpf-pos-radius', type=float, default=0.05, help='FLOOR of the detector-frame offset radius per TPF, px (raised from the measured WCS/PRF residual)')
    ap.add_argument('--prf-sigma', type=float, default=0.03, help='ensemble PRF width scale error (fraction)')
    ap.add_argument('--boot', type=int, default=300, help='bootstrap resamples for the nominal errors')
    ap.add_argument('--block-days', type=float, default=3.0, help='moving-block bootstrap block length, days')
    ap.add_argument('--cl', type=float, default=0.95, help='fraction of draws a host must win')
    ap.add_argument('--zmin', type=float, default=3.0, help='min signal / sigma of the host')
    ap.add_argument('--cand-arcsec', type=float, default=12.0, help='candidate hosts: sources within this radius')
    ap.add_argument('--ninj', type=int, default=24, help='injection trials per injected source (8 directions x 3 magnitudes)')
    ap.add_argument('--inj-prf-sigma', type=float, default=0.05, help='injection PRF width scale error (fraction)')
    ap.add_argument('--prf-tol', type=float, default=0.02, help='max |lattice sum - 1| of the raw PRF')
    ap.add_argument('--target-gaia', default=None, help='Gaia source_id of the catalogue target whose "ON TARGET" label '
                    'is wanted (default: the Gaia source nearest --ra/--dec, which anchors the frame)')
    ap.add_argument('--nsig', type=float, default=2.5, help='derived radii = nsig x 1-sigma position error (uniform disc)')
    ap.add_argument('--fixed-radii', action='store_true', help='use --pos-radius / --tpf-pos-radius as fixed values (v2 behaviour)')
    ap.add_argument('--wcs-corr', type=float, default=0.5, help='correlation of the per-TPF detector-frame position errors between sources (0 = independent)')
    ap.add_argument('--pm-prior-mas', type=float, default=10.0, help='assumed pm error (mas/yr) of Gaia sources without a proper motion')
    ap.add_argument('--min-events', type=int, default=4, help='transit mode: fewer usable events than this -> INCONCLUSIVE (bootstrap unstable)')
    ap.add_argument('--leak-flip-max', type=float, default=0.05, help='veto if the injected host signal is attributed to another source in more than this fraction of injections')
    ap.add_argument('--leak-median-max', type=float, default=0.25, help='veto if the median leakage into another source exceeds this fraction of the host recovery')
    ap.add_argument('--noinject', action='store_true')
    ap.add_argument('--seed', type=int, default=20241217)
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
    out = analyze(a, sources, tpfs, cachedir)
    json.dump(out, open(a.out, 'w'), indent=1, default=float)
    for k in ('sources', 'combined', 'ensemble', 'condition_number', 'prf_lattice_max_dev', 'leakage'):
        print(k.upper(), json.dumps(out.get(k), default=float))
    print('VERDICT', out.get('ensemble', {}).get('verdict'))


if __name__ == '__main__':
    main()
