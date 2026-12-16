"""Synthetic check of tools/analysis/diff_image_periodic.py. Four quarters of 11x11 pixels, each rotated by
90 degrees on the sky like Kepler's seasons, a bright target and a fainter neighbour 8 arcsec to the east.
A shallow periodic signal (400 ppm of the target's flux, P 5 d, 2.5 h, 1,000 ppm noise per cadence) is put
on the target or on the neighbour. On target: the combined offset must be small. On the neighbour: both
methods must point at the neighbour on the sky, significantly away from the target."""
import os, sys, tempfile
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..', 'tools', 'analysis'))
import diff_image_periodic as dp

N = 11
C = 5.0
RA0, DEC0 = 290.0, 45.0
NB_EAST = 8.0              # arcsec east of the target
P, EPOCH, DUR = 5.0, 1000.3, 2.5


def psf(x0, y0, s=1.1):
    yy, xx = np.indices((N, N))
    g = np.exp(-((xx - x0) ** 2 + (yy - y0) ** 2) / (2 * s * s))
    return g / g.sum()


def wcs_for(rot):
    w = WCS(naxis=2)
    w.wcs.crpix = [C + 1, C + 1]; w.wcs.crval = [RA0, DEC0]
    s = dp.KEPLER_PIX_ARCSEC / 3600
    c, sn = np.cos(np.radians(rot)), np.sin(np.radians(rot))
    w.wcs.cd = np.array([[-s * c, s * sn], [s * sn, s * c]])
    w.wcs.ctype = ['RA---TAN', 'DEC--TAN']
    return w


def make(path, q, on_target, rng, depth=4e-4):
    w = wcs_for(90 * q)
    ra_n = RA0 + NB_EAST / 3600 / np.cos(np.radians(DEC0))
    xn, yn = w.all_world2pix([[ra_n, DEC0]], 0)[0]
    t = EPOCH - 2 + 93 * q + np.arange(0, 90, 0.02043)
    F_t, F_n = 2e5, 4e4
    ph = ((t - EPOCH) / P + 0.5) % 1 - 0.5
    intr = np.abs(ph * P) < DUR / 48
    ft = np.full(len(t), F_t); fn = np.full(len(t), F_n)
    (ft if on_target else fn)[intr] -= depth * F_t
    trend = 1 + 1e-4 * np.sin(t / 7)
    cube = (ft[:, None, None] * psf(C, C) + fn[:, None, None] * psf(xn, yn)) * trend[:, None, None]
    cube += rng.normal(0, 1, cube.shape) * np.sqrt(np.clip(cube, 1, None)) * 0.45   # ~1,000 ppm per cadence in total
    p0 = fits.PrimaryHDU()
    for k, v in (('RA_OBJ', RA0), ('DEC_OBJ', DEC0), ('QUARTER', q + 1), ('MODULE', 10 + q), ('OUTPUT', 1)):
        p0.header[k] = v
    cols = [fits.Column('TIME', 'D', array=t), fits.Column('FLUX', f'{N * N}E', dim=f'({N},{N})', array=cube.astype(np.float32)),
            fits.Column('QUALITY', 'J', array=np.zeros(len(t), int))]
    ap = np.ones((N, N), np.int32); ap[3:8, 3:8] |= 2
    fits.HDUList([p0, fits.BinTableHDU.from_columns(cols), fits.ImageHDU(ap, header=w.to_header())]).writeto(path, overwrite=True)
    return f'{ra_n},{DEC0}'


def main():
    d = tempfile.mkdtemp()
    for on in (True, False):
        rng = np.random.default_rng(11)
        qs = []
        for q in range(4):
            p = os.path.join(d, f'q{q}_{on}.fits')
            nb = make(p, q, on, rng)
            qs.append(dp.quarter_rows(p, P, EPOCH, DUR / 24))
        res, _ = dp.analyse_quarters(qs, [nb])
        c, s = res['centroid'], res['psf']
        print(on, res['depth_ppm'], res['depth_err_ppm'], c, s, res['neighbours'])
        assert len(res['groups']) == 4
        if on:
            assert 300 < res['depth_ppm'] < 500, res
            assert s['offset_arcsec'] < 1.5 and s['offset_sigma'] < 3, res
        else:
            assert s['offset_sigma'] > 3 and c['offset_sigma'] > 3, res
            assert res['neighbours'][0]['psf_distance_arcsec'] < 2.5, res
            assert c['east_arcsec'] > 3.0, res
    print('diff_image_periodic synthetic test OK')


if __name__ == '__main__':
    main()
