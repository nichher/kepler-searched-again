"""kbonus_to_llc.py --invert must write the reflected light curve (review 2026-12-16: it used to invert after
writing, so the flipped-control vetting saw the real light curves). Synthetic KBonus file, no network."""
import os, subprocess, sys, tempfile
import numpy as np
from astropy.io import fits

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
CONV = os.path.join(ROOT, 'tools', 'kbonus', 'kbonus_to_llc.py')


def make_kbonus(path, rng):
    hdus = [fits.PrimaryHDU()]
    hdus[0].header['HLSPID'] = 'KBONUS-BKG'; hdus[0].header['OBJECT'] = 'synthetic'
    stitched_cad, stitched_f, stitched_e = [], [], []
    truth = {}
    for q, c0 in ((1, 1105), (2, 5000)):
        n = 3000
        cad = np.arange(c0, c0 + n, dtype=np.int32)
        f = 1000 + rng.normal(0, 1, n)
        dip = (np.arange(n) % 500) < 10                  # 2 % box dips every 500 cadences
        f[dip] -= 20
        f[100:140] = np.nan                              # an interior gap
        e = np.full(n, 1.0)
        cols = [fits.Column('TIME', 'D', array=(cad - 1105) * 0.0204 + 131.5),
                fits.Column('CADENCENO', 'J', array=cad),
                fits.Column('FLUX', 'E', array=f.astype(np.float32)), fits.Column('FLUX_ERR', 'E', array=e.astype(np.float32)),
                fits.Column('SAP_FLUX', 'E', array=(f * 1.1).astype(np.float32)), fits.Column('SAP_FLUX_ERR', 'E', array=e.astype(np.float32)),
                fits.Column('SAP_QUALITY', 'J', array=np.zeros(n, np.int32)),
                fits.Column('CENTROID_COLUMN', 'E', array=np.zeros(n, np.float32)),
                fits.Column('CENTROID_ROW', 'E', array=np.zeros(n, np.float32))]
        h = fits.BinTableHDU.from_columns(cols, name=f'LIGHTCURVE_Q{q}')
        h.header['PSFFRAC'] = 0.9
        hdus.append(h)
        truth[q] = (cad, f.astype(np.float32).astype(float), dip)
        stitched_cad.append(cad); stitched_f.append(f / np.nanmedian(f)); stitched_e.append(e / 1000)
    st = fits.BinTableHDU.from_columns([
        fits.Column('CADENCENO', 'J', array=np.concatenate(stitched_cad)),
        fits.Column('PSF_FLAT_FLUX', 'E', array=np.concatenate(stitched_f).astype(np.float32)),
        fits.Column('PSF_FLAT_FLUX_ERR', 'E', array=np.concatenate(stitched_e).astype(np.float32)),
        fits.Column('FLATTEN_MASK', 'L', array=np.zeros(sum(map(len, stitched_cad)), bool))], name='LIGHTCURVE_STITCHED')
    hdus.append(st)
    fits.HDUList(hdus).writeto(path)
    return truth


def convert(src, out, *extra, flux='psf'):
    r = subprocess.run([sys.executable, CONV, src, out, '900000001', '--flux', flux, '--min-psffrac', '0.5', *extra],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return {q: fits.getdata(os.path.join(out, f'kplr900000001-q{q:02d}_llc.fits')) for q in (1, 2)}


def main():
    rng = np.random.default_rng(3)
    with tempfile.TemporaryDirectory() as t:
        truth = make_kbonus(os.path.join(t, 'kb.fits'), rng)
        for flux in ('psf', 'flat'):                     # vet_pilot.sh uses --flux flat
          norm = convert(os.path.join(t, 'kb.fits'), os.path.join(t, 'n' + flux), flux=flux)
          inv = convert(os.path.join(t, 'kb.fits'), os.path.join(t, 'i' + flux), '--invert', flux=flux)
          for q, (cad, f, dip) in truth.items():
              fn = np.asarray(norm[q]['PDCSAP_FLUX'], float); fi = np.asarray(inv[q]['PDCSAP_FLUX'], float)
              ok = np.isfinite(fn)
              assert np.array_equal(ok, np.isfinite(fi)), 'inversion must keep the gaps'
              good = np.flatnonzero(ok)
              seg = np.arange(good[0], good[-1] + 1)
              m = np.median(np.interp(seg, good, fn[good]))           # export_tps.py KR_INVERT reflection point
              assert np.allclose(fi[ok], 2 * m - fn[ok], rtol=0, atol=1e-6 * max(1.0, abs(m))), f'{flux} q{q}: not reflected about the segment median'
              # the 2 % dips must be 2 % brightenings in the inverted file
              assert np.nanmean(fn[dip]) < m - 0.015 * m and np.nanmean(fi[dip]) > m + 0.015 * m, f'{flux} q{q}: dips not flipped'
              si = np.asarray(inv[q]['SAP_FLUX'], float); sn = np.asarray(norm[q]['SAP_FLUX'], float)
              assert np.nanmean(si[dip]) > np.nanmedian(si) and np.nanmean(sn[dip]) < np.nanmedian(sn), f'q{q}: SAP not flipped'
    print('kbonus_to_llc --invert writes the reflected light curve: ok')


if __name__ == '__main__':
    main()
