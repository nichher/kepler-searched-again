#!/usr/bin/env python3
"""KBonus-BKG light curve (one multi-extension FITS per Gaia source) -> per-quarter files shaped like
Kepler long-cadence light curves (kplr<PID>-q<NN>_llc.fits), so the unchanged pipeline reads them:
tools/export_tps.py (search input) and tools/analysis/vet_periodic.py (via its lc cache).

Usage: kbonus_to_llc.py KBONUS.fits OUTDIR PID [--flux psf|sap|auto]

Column mapping, per quarter (KBonus LIGHTCURVE_Q<n> extensions):
  --flux flat: PDCSAP_FLUX(_ERR) <- PSF_FLAT_FLUX(_ERR) of LIGHTCURVE_STITCHED (KBonus's flattened PSF flux),
                matched by CADENCENO, same PSFFRAC gate.
  PDCSAP_FLUX(_ERR)  <- FLUX(_ERR): KBonus corrected PSF photometry (velocity-aberration/perturbation
                        corrected; NOT flattened, so TPS does its own detrending as it does on PDC).
                        --flux auto (default): a quarter with < 50 % finite PSF flux uses SAP_FLUX instead.
  SAP_FLUX(_ERR)     <- SAP_FLUX(_ERR) (KBonus aperture photometry on the source's PSF-shaped aperture)
  MOM_CENTR1/2       <- CENTROID_COLUMN / CENTROID_ROW
  SAP_QUALITY        <- SAP_QUALITY
  header CROWDSAP    not written (not in the KBonus file): the vetter reads it as unknown (NaN)
Q0 is written too; export_tps.py's DR25 cadence range (1105-72531) drops it, as for Kepler targets.
Prints one line per quarter: q, n, finite fraction, flux source used.
"""
import argparse, os, sys
import numpy as np
from astropy.io import fits


def reflect_quarter(f):
    """2*m - f on the finite values, m = median of the first..last finite span with gaps linearly filled
    (tools/export_tps.py KR_INVERT, NASA's segment median); non-finite values stay non-finite."""
    f = np.asarray(f, float).copy()
    good = np.flatnonzero(np.isfinite(f))
    if good.size == 0:
        return f
    seg = np.arange(good[0], good[-1] + 1)
    m = np.median(np.interp(seg, good, f[good]))
    f[good] = 2 * m - f[good]
    return f


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('src'); ap.add_argument('outdir'); ap.add_argument('pid', type=int)
    ap.add_argument('--flux', choices=('psf', 'sap', 'auto', 'flat'), default='auto')
    ap.add_argument('--min-psffrac', type=float, default=0.0,
                    help='quarters whose header PSFFRAC (share of the PSF on the stamp) is below this are written as '
                         'gaps: off-stamp seasons have 3-9x the scatter and 10%% drifts that TPS detects at every '
                         'period (KBonus pilot kbv1: every source detected, 6 passes each). KBonus_star default 0.5')
    ap.add_argument('--invert', action='store_true',
                    help='flip PDCSAP_FLUX about its per-quarter median (vetting the KR_INVERT false-alarm runs; the search '
                         'flips in export_tps.py the same way)')
    ap.add_argument('--min-quarters', type=int, default=1,
                    help='exit 3 (skip the source) if fewer quarters than this pass the PSFFRAC gate')
    a = ap.parse_args()
    if not (0 <= a.min_psffrac <= 1) or a.min_quarters < 1:
        sys.exit('--min-psffrac must be in [0, 1] and --min-quarters >= 1')
    if not (0 < a.pid < 10**9):
        sys.exit('pid must be 1..999999999')
    os.makedirs(a.outdir, exist_ok=True)
    names = []
    good = 0
    with fits.open(a.src) as h:
        hid = h[0].header.get('HLSPID', '')
        if 'KBONUS' not in str(hid).upper():
            sys.exit(f'{a.src}: not a KBonus file (HLSPID={hid!r})')
        obj = h[0].header.get('OBJECT', '')
        flatmap = {}
        if a.flux == 'flat':   # KBonus PSF_FLAT_FLUX (their detrended PSF flux) from the stitched extension, by cadence
            st = h['LIGHTCURVE_STITCHED'].data
            for c, f, e in zip(np.asarray(st['CADENCENO']), np.asarray(st['PSF_FLAT_FLUX'], float), np.asarray(st['PSF_FLAT_FLUX_ERR'], float)):
                flatmap[int(c)] = (f, e)
        for ext in h:
            if not ext.name.startswith('LIGHTCURVE_Q'):
                continue
            q = int(ext.name[len('LIGHTCURVE_Q'):])
            d = ext.data
            n = len(d)
            if n == 0:
                continue
            psf = np.asarray(d['FLUX'], float); psfe = np.asarray(d['FLUX_ERR'], float)
            sap = np.asarray(d['SAP_FLUX'], float); sape = np.asarray(d['SAP_FLUX_ERR'], float)
            fpsf = np.isfinite(psf).mean()
            use = a.flux if a.flux != 'auto' else ('psf' if fpsf >= 0.5 else 'sap')
            if use == 'flat':
                cad = np.asarray(d['CADENCENO'], int)
                flux = np.array([flatmap.get(int(c), (np.nan, np.nan))[0] for c in cad], float)
                ferr = np.array([flatmap.get(int(c), (np.nan, np.nan))[1] for c in cad], float)
            else:
                flux, ferr = (psf, psfe) if use == 'psf' else (sap, sape)
            pff = float(ext.header.get('PSFFRAC', np.nan))
            gate = not (pff >= a.min_psffrac) and a.min_psffrac > 0
            if gate:
                flux = np.full(n, np.nan); ferr = np.full(n, np.nan); use = 'gated'
            # non-positive PSF fluxes (a fit that went to zero) are not usable as a normalised light curve
            bad = ~(np.isfinite(flux) & (flux > 0))
            flux = np.where(bad, np.nan, flux); ferr = np.where(bad, np.nan, ferr)
            if a.invert:
                # Reflect BEFORE writing (review 2026-12-16: the old code inverted after writeto, so --invert never
                # reached the files and the flipped control was vetted on the real light curves). Same reflection
                # point as tools/export_tps.py KR_INVERT: the median of the quarter's segment (first to last valid
                # cadence) with interior gaps linearly filled, i.e. what the search saw.
                flux = reflect_quarter(flux)
                sap = reflect_quarter(np.where(np.isfinite(sap) & (sap > 0), sap, np.nan))
            cols = [
                fits.Column('TIME', 'D', array=np.asarray(d['TIME'], float)),
                fits.Column('CADENCENO', 'J', array=np.asarray(d['CADENCENO'], np.int32)),
                fits.Column('PDCSAP_FLUX', 'E', array=flux.astype(np.float32)),
                fits.Column('PDCSAP_FLUX_ERR', 'E', array=ferr.astype(np.float32)),
                fits.Column('SAP_FLUX', 'E', array=sap.astype(np.float32)),
                fits.Column('SAP_FLUX_ERR', 'E', array=sape.astype(np.float32)),
                fits.Column('SAP_QUALITY', 'J', array=np.asarray(d['SAP_QUALITY'], np.int32)),
                fits.Column('MOM_CENTR1', 'E', array=np.asarray(d['CENTROID_COLUMN'], np.float32)),
                fits.Column('MOM_CENTR2', 'E', array=np.asarray(d['CENTROID_ROW'], np.float32)),
            ]
            ph = fits.PrimaryHDU()
            ph.header['KEPLERID'] = a.pid; ph.header['QUARTER'] = q
            ph.header['OBJECT'] = str(obj); ph.header['KBSRC'] = os.path.basename(a.src)[:68]
            ph.header['KBFLUX'] = use
            th = fits.BinTableHDU.from_columns(cols, name='LIGHTCURVE')
            name = f'kplr{a.pid:09d}-q{q:02d}_llc.fits'
            fits.HDUList([ph, th]).writeto(os.path.join(a.outdir, name), overwrite=True)
            names.append(name)
            # good quarter (MAI-2): Q1-Q17 only (export_tps.py drops Q0), and >= 50 % of cadences with finite
            # positive flux AND finite positive uncertainty (cadences export_tps.py actually keeps)
            usable = np.isfinite(flux) & (flux > 0) & np.isfinite(ferr) & (ferr > 0)
            if use != 'gated' and 1 <= q <= 17 and usable.mean() >= 0.5:
                good += 1
            print(f'q {q} n {n} psffrac {pff:.2f} psf_finite {fpsf:.2f} flux {use}')
    if not names:
        sys.exit(f'{a.src}: no quarter extensions')
    print(f'good quarters {good}')
    if good < a.min_quarters:
        print(f'skip: {good} good quarters < {a.min_quarters}', file=sys.stderr)
        sys.exit(3)
    # vet_events.fetch trusts a cache directory that has a MANIFEST of complete files
    with open(os.path.join(a.outdir, 'MANIFEST'), 'w') as f:
        f.write('\n'.join(names) + '\n')


if __name__ == '__main__':
    main()
