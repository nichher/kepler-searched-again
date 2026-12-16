"""Synthetic check of tools/analysis/diff_image.py: an 11x11 TPF with a bright target at the centre and a
fainter neighbour 2 pixels (8 arcsec) away, Gaussian PSFs, noise and a slow trend. A 1,000 ppm (of the target's
flux) 15 h dip put on the target must give a difference centroid on the target with high correlation;
the same flux loss put on the neighbour must give an offset of about 2 pixels toward it."""
import os, sys, tempfile
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..', 'tools', 'analysis'))
import diff_image as di

N = 11
CX = CY = 5.0
NX, NY = 7.0, 5.0          # neighbour two pixels to the right


def psf(x0, y0, s=1.1):
    yy, xx = np.indices((N, N))
    g = np.exp(-((xx - x0) ** 2 + (yy - y0) ** 2) / (2 * s * s))
    return g / g.sum()


def make(path, on_target, depth=1e-3):
    rng = np.random.default_rng(3)
    t = 1000.0 + np.arange(0, 6.0, 0.02043)            # Kepler long cadence, BKJD
    t0, T = 1003.0, 15 / 24
    F_t, F_n = 2e5, 4e4                                  # e-/s; the neighbour is ~1.7 mag fainter
    intr = np.abs(t - t0) < T / 2
    loss = depth * F_t                                   # same lost flux in both cases
    ft = np.full(len(t), F_t)
    fn = np.full(len(t), F_n)
    (ft if on_target else fn)[intr] -= loss
    trend = 1 + 2e-4 * (t - t0)
    cube = (ft[:, None, None] * psf(CX, CY) + fn[:, None, None] * psf(NX, NY)) * trend[:, None, None]
    cube += rng.normal(0, np.sqrt(np.clip(cube, 1, None) * 1800) / 1800)   # shot noise, 30-min cadence
    w = WCS(naxis=2)
    w.wcs.crpix = [CX + 1, CY + 1]; w.wcs.crval = [290.0, 45.0]
    w.wcs.cdelt = [-di.KEPLER_PIX_ARCSEC / 3600, di.KEPLER_PIX_ARCSEC / 3600]; w.wcs.ctype = ['RA---TAN', 'DEC--TAN']
    p0 = fits.PrimaryHDU(); p0.header['RA_OBJ'] = 290.0; p0.header['DEC_OBJ'] = 45.0; p0.header['QUARTER'] = 99
    cols = [fits.Column('TIME', 'D', array=t), fits.Column('FLUX', f'{N * N}E', dim=f'({N},{N})', array=cube.astype(np.float32)),
            fits.Column('QUALITY', 'J', array=np.zeros(len(t), int))]
    h1 = fits.BinTableHDU.from_columns(cols)
    ap = np.ones((N, N), np.int32); ap[3:8, 3:8] |= 2
    h2 = fits.ImageHDU(ap, header=w.to_header())
    fits.HDUList([p0, h1, h2]).writeto(path, overwrite=True)
    return 1003.0 + di.BKJD_TO_MJD


def main():
    d = tempfile.mkdtemp()
    for on in (True, False):
        p = os.path.join(d, f'tpf_{on}.fits')
        mjd = make(p, on)
        w = WCS(fits.getheader(p, 2))
        ra_n, dec_n = w.all_pix2world([[NX, NY]], 0)[0]
        res = di.analyse(p, mjd, 15.0, [f'{ra_n},{dec_n}'])[0]
        print(on, res['depth_ppm'], res['corr'], res['offset_from_target_px'], res['offset_from_target_sigma'],
              res['neighbours'][0]['diff_centroid_distance_arcsec'])
        if on:
            assert res['offset_from_target_px'] < 0.3, res
            assert res['corr'] > 0.9, res
            assert 800 < res['depth_ppm'] < 1200, res
        else:
            assert res['offset_from_target_px'] > 1.5, res
            assert res['neighbours'][0]['diff_centroid_distance_arcsec'] < 2.0, res
            assert res['offset_from_target_sigma'] > 3, res
    print('diff_image synthetic test OK')


if __name__ == '__main__':
    main()
