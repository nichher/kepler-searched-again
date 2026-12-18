"""Fetch all Kepler long-cadence quarters for a list of KICs from the public STScI S3 bucket.
Usage: python3 -I fetch_all.py KICLIST OUTDIR [threads]. Writes OUTDIR/<kic>.npz (time, pdc, qual, quarter), float32/int."""
import os, re, sys, tempfile, shutil, urllib.request
import numpy as np
from concurrent.futures import ThreadPoolExecutor
S3 = 'https://stpubdata.s3.amazonaws.com'
def get(u, tries=5):
    for i in range(tries):
        try:
            return urllib.request.urlopen(u, timeout=90).read()
        except Exception:
            if i == tries - 1:
                raise
def one(kic, outdir):
    from astropy.io import fits
    out = os.path.join(outdir, f'{kic}.npz')
    if os.path.exists(out):
        return kic, 'cached'
    kp = f'{kic:09d}'; pre = f'kepler/public/lightcurves/{kp[:4]}/{kp}/'
    keys = sorted(set(re.findall(rf'<Key>({re.escape(pre)}kplr{kp}-\d+_llc\.fits)</Key>',
                                 get(f'{S3}/?list-type=2&prefix={pre}').decode())))
    if not keys:
        return kic, 'none'
    d = tempfile.mkdtemp(); parts = []
    try:
        for k in keys:
            p = os.path.join(d, 'f.fits'); open(p, 'wb').write(get(f'{S3}/{k}'))
            with fits.open(p, memmap=False) as h:
                if int(h[0].header.get('KEPLERID', -1)) != kic:
                    raise IOError('KEPLERID mismatch')
                q = int(h[0].header['QUARTER']); x = h[1].data
                parts.append((np.asarray(x['TIME'], np.float64), np.asarray(x['PDCSAP_FLUX'], np.float32),
                              np.asarray(x['SAP_QUALITY'], np.int32), np.full(len(x), q, np.int16)))
        c = [np.concatenate(v) for v in zip(*parts)]
        tmp = out + '.part.npz'
        np.savez(tmp, time=c[0], pdc=c[1], qual=c[2], quarter=c[3])
        np.load(tmp)['time']
        os.replace(tmp, out)
        return kic, 'ok'
    except Exception as e:
        return kic, f'error {type(e).__name__}'
    finally:
        shutil.rmtree(d, ignore_errors=True)
if __name__ == '__main__':
    kics = [int(x) for x in open(sys.argv[1]).read().split()]
    os.makedirs(sys.argv[2], exist_ok=True)
    n = int(sys.argv[3]) if len(sys.argv) > 3 else 8
    with ThreadPoolExecutor(n) as ex:
        for i, (k, s) in enumerate(ex.map(lambda k: one(k, sys.argv[2]), kics)):
            print(i, k, s, flush=True)
