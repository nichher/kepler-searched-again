"""Fetch a time series of small cutouts (one detector, one pointing group) from public Roman L2 images,
plus the matching L4 per-exposure catalogue rows inside the box.

usage: fetch_series.py PROG NAMES.txt Y0 Y1 X0 X1 OUT.npz [THREADS]
  NAMES.txt: one L2 *_cal.asdf name per line (same detector and pointing).
Output npz: data/err (float32, n_frame x ny x nx), dq (uint32), t_bjd (mid-exposure BJD_TDB), names,
            box, and per-frame catalogue rows (cat_x, cat_y, cat_flux, cat_flag, cat_frame) inside the box.
Disk: ~0.7 MB per 256x256 frame.
"""
import concurrent.futures as cf
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '..', 'ts'))
from asdf_cut import cutout, BASE  # noqa: E402
from rcat import fetch  # noqa: E402

CATCOLS = ['x_psf', 'y_psf', 'ra_psf', 'dec_psf', 'psf_flux', 'psf_flux_err', 'psf_flags']


def one(prog, name, box):
    y0, y1, x0, x1 = box
    c = cutout(f'{BASE}/{prog}/L2/{name}', y0, y1, x0, x1)
    cat = fetch(prog, name.replace('_cal.asdf', '_cat.parquet'), CATCOLS)
    # catalogue x/y are 0-based detector pixels (checked against the cutout peaks in tests/test_roman_bulge.py)
    m = (cat['x_psf'] >= x0) & (cat['x_psf'] < x1) & (cat['y_psf'] >= y0) & (cat['y_psf'] < y1)
    rows = {k: np.asarray(cat[k])[m] for k in CATCOLS}
    rows['x_psf'] = rows['x_psf'] - x0
    rows['y_psf'] = rows['y_psf'] - y0
    return name, c, rows, cat['meta']


def bjd_mid(meta, ra, dec):
    from astropy.time import Time
    from astropy.coordinates import SkyCoord, EarthLocation
    import astropy.units as u
    geo = EarthLocation.from_geocentric(0, 0, 0, unit=u.m)
    t = Time([m['start_time'] for m in meta], format='isot', scale='utc', location=geo) + \
        np.array([float(m['exposure_time']) for m in meta]) / 2 * u.s
    return (t.tdb + t.light_travel_time(SkyCoord(ra * u.deg, dec * u.deg))).jd  # geocentric; <=5 s at L2


def main(prog, names, box, out, threads=6):
    res = []
    with cf.ThreadPoolExecutor(threads) as ex:
        futs = {ex.submit(one, prog, n, box): n for n in names}
        for f in cf.as_completed(futs):
            try:
                res.append(f.result())
            except Exception as e:  # keep going; report
                print('FAILED', futs[f], str(e)[:120], flush=True)
    res.sort(key=lambda r: r[3]['start_time'])
    ra0 = np.nanmedian(np.concatenate([r[2]['ra_psf'] for r in res]))
    de0 = np.nanmedian(np.concatenate([r[2]['dec_psf'] for r in res]))
    t = bjd_mid([r[3] for r in res], ra0, de0)
    qual = np.array([r[3].get('engineering_quality', 'OK') == 'OK' for r in res])
    cat = {k: np.concatenate([r[2][k] for r in res]) for k in CATCOLS}
    cat_frame = np.concatenate([np.full(len(r[2]['x_psf']), i) for i, r in enumerate(res)])
    np.savez_compressed(out, data=np.stack([r[1]['data'] for r in res]).astype(np.float32),
                        err=np.stack([r[1]['err'] for r in res]).astype(np.float32),
                        dq=np.stack([r[1]['dq'] for r in res]).astype(np.uint32),
                        t_bjd=t, qual=qual, names=np.array([r[0] for r in res]), box=np.array(box),
                        exptime=np.array([float(r[3]['exposure_time']) for r in res]),
                        cat_frame=cat_frame, **{'cat_' + k: v for k, v in cat.items()})
    print('frames', len(res), 'of', len(names), 'bytes fetched', sum(r[1]['bytes'] for r in res))


if __name__ == '__main__':
    prog, nf = sys.argv[1], sys.argv[2]
    box = tuple(map(int, sys.argv[3:7]))
    names = [l.strip() for l in open(nf) if l.strip()]
    main(prog, names, box, sys.argv[7], int(sys.argv[8]) if len(sys.argv) > 8 else 6)
