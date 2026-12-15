#!/usr/bin/env python3
"""KBonus-BKG light curve (one multi-extension FITS per Gaia source) -> per-quarter files shaped like
Kepler long-cadence light curves (kplr<PID>-q<NN>_llc.fits), so the unchanged pipeline reads them:
tools/export_tps.py (search input) and tools/analysis/vet_periodic.py (via its lc cache).

Usage: kbonus_to_llc.py KBONUS.fits OUTDIR PID [--flux psf|sap|auto]

Column mapping, per quarter (KBonus LIGHTCURVE_Q<n> extensions):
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


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('src'); ap.add_argument('outdir'); ap.add_argument('pid', type=int)
    ap.add_argument('--flux', choices=('psf', 'sap', 'auto'), default='auto')
    a = ap.parse_args()
    if not (0 < a.pid < 10**9):
        sys.exit('pid must be 1..999999999')
    os.makedirs(a.outdir, exist_ok=True)
    names = []
    with fits.open(a.src) as h:
        hid = h[0].header.get('HLSPID', '')
        if 'KBONUS' not in str(hid).upper():
            sys.exit(f'{a.src}: not a KBonus file (HLSPID={hid!r})')
        obj = h[0].header.get('OBJECT', '')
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
            flux, ferr = (psf, psfe) if use == 'psf' else (sap, sape)
            # non-positive PSF fluxes (a fit that went to zero) are not usable as a normalised light curve
            bad = ~(np.isfinite(flux) & (flux > 0))
            flux = np.where(bad, np.nan, flux); ferr = np.where(bad, np.nan, ferr)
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
            print(f'q {q} n {n} psf_finite {fpsf:.2f} flux {use}')
    if not names:
        sys.exit(f'{a.src}: no quarter extensions')
    # vet_events.fetch trusts a cache directory that has a MANIFEST of complete files
    with open(os.path.join(a.outdir, 'MANIFEST'), 'w') as f:
        f.write('\n'.join(names) + '\n')


if __name__ == '__main__':
    main()
