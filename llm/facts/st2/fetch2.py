"""Fetch Kepler long-cadence light curves with engineering/ancillary columns from the public STScI S3 bucket.

Usage: python3 -I fetch2.py KICLIST OUTDIR [threads]
Writes OUTDIR/<kic>.npz with, per cadence (float32 unless noted):
  time (float64, BKJD), pdc, sap, bkg (SAP_BKG), c1/c2 (MOM_CENTR1/2), p1/p2 (POS_CORR1/2),
  qual (int32 SAP_QUALITY), quarter (int16), chan (int16, CCD channel of that quarter).
The fetch is the same as fetch_all.py (one S3 listing per star, every *_llc.fits); KEPLERID is checked.
"""
import os, re, sys, tempfile, shutil, urllib.request
import numpy as np
from concurrent.futures import ThreadPoolExecutor

S3 = 'https://stpubdata.s3.amazonaws.com'
COLS = (('pdc', 'PDCSAP_FLUX'), ('sap', 'SAP_FLUX'), ('bkg', 'SAP_BKG'), ('c1', 'MOM_CENTR1'),
        ('c2', 'MOM_CENTR2'), ('p1', 'POS_CORR1'), ('p2', 'POS_CORR2'))


def get(u, tries=5):
    for i in range(tries):
        try:
            return urllib.request.urlopen(u, timeout=90).read()
        except Exception:
            if i == tries - 1:
                raise


def fetch_one(kic):
    """Returns a dict of concatenated arrays (or None if the star has no long-cadence files)."""
    from astropy.io import fits
    kp = f'{kic:09d}'
    pre = f'kepler/public/lightcurves/{kp[:4]}/{kp}/'
    keys = sorted(set(re.findall(rf'<Key>({re.escape(pre)}kplr{kp}-\d+_llc\.fits)</Key>',
                                 get(f'{S3}/?list-type=2&prefix={pre}').decode())))
    if not keys:
        return None
    d = tempfile.mkdtemp()
    parts = {k: [] for k in ('time', 'qual', 'quarter', 'chan') + tuple(c for c, _ in COLS)}
    try:
        for k in keys:
            p = os.path.join(d, 'f.fits')
            with open(p, 'wb') as fo:
                fo.write(get(f'{S3}/{k}'))
            with fits.open(p, memmap=False) as h:
                if int(h[0].header.get('KEPLERID', -1)) != kic:
                    raise IOError('KEPLERID mismatch')
                q = int(h[0].header['QUARTER'])
                ch = int(h[0].header.get('CHANNEL', -1))
                x = h[1].data
                n = len(x)
                parts['time'].append(np.asarray(x['TIME'], np.float64))
                parts['qual'].append(np.asarray(x['SAP_QUALITY'], np.int32))
                parts['quarter'].append(np.full(n, q, np.int16))
                parts['chan'].append(np.full(n, ch, np.int16))
                for c, col in COLS:
                    parts[c].append(np.asarray(x[col], np.float32))
    finally:
        shutil.rmtree(d, ignore_errors=True)
    return {k: np.concatenate(v) for k, v in parts.items()}


def one(kic, outdir):
    out = os.path.join(outdir, f'{kic}.npz')
    if os.path.exists(out):
        return kic, 'cached'
    try:
        z = fetch_one(kic)
        if z is None:
            return kic, 'none'
        tmp = out + '.part.npz'
        np.savez(tmp, **z)
        np.load(tmp)['time']
        os.replace(tmp, out)
        return kic, 'ok'
    except Exception as e:
        return kic, f'error {type(e).__name__}'


if __name__ == '__main__':
    kics = [int(x) for x in open(sys.argv[1]).read().split()]
    os.makedirs(sys.argv[2], exist_ok=True)
    n = int(sys.argv[3]) if len(sys.argv) > 3 else 8
    with ThreadPoolExecutor(n) as ex:
        for i, (k, s) in enumerate(ex.map(lambda k: one(k, sys.argv[2]), kics)):
            print(i, k, s, flush=True)
