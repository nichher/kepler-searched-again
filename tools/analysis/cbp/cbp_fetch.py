"""Download every Kepler long-cadence quarter for a list of KICs from the public STScI S3 mirror.
Usage: cbp_fetch.py LIST.csv OUTDIR [threads]. LIST.csv needs a 'kic' column. Writes OUTDIR/<kic>.npz
(time, pdc, pdc_err, sap, qual, quarter). Read-only use of downloaded files; nothing is executed from them."""
import csv, os, re, sys, tempfile, shutil, urllib.request, numpy as np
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
    kp = f'{kic:09d}'
    pre = f'kepler/public/lightcurves/{kp[:4]}/{kp}/'
    keys = sorted(set(re.findall(rf'<Key>({re.escape(pre)}kplr{kp}-\d+_llc\.fits)</Key>',
                                 get(f'{S3}/?list-type=2&prefix={pre}').decode())))
    if not keys:
        return kic, 'no-files'
    d = tempfile.mkdtemp()
    parts = []
    try:
        for k in keys:
            p = os.path.join(d, 'f.fits')
            with open(p, 'wb') as fo:
                fo.write(get(f'{S3}/{k}'))
            with fits.open(p, memmap=False) as h:
                if int(h[0].header.get('KEPLERID', -1)) != kic:
                    raise IOError('KEPLERID mismatch')
                q = int(h[0].header['QUARTER'])
                x = h[1].data
                parts.append((np.asarray(x['TIME'], float), np.asarray(x['PDCSAP_FLUX'], float),
                              np.asarray(x['PDCSAP_FLUX_ERR'], float), np.asarray(x['SAP_FLUX'], float),
                              np.asarray(x['SAP_QUALITY'], np.int64), np.full(len(x), q, np.int32)))
        c = [np.concatenate(v) for v in zip(*parts)]
        np.savez_compressed(out, time=c[0], pdc=c[1], pdc_err=c[2], sap=c[3], qual=c[4], quarter=c[5])
        return kic, f'ok {len(parts)}q'
    finally:
        shutil.rmtree(d, ignore_errors=True)

if __name__ == '__main__':
    kics = [int(r['kic']) for r in csv.DictReader(open(sys.argv[1]))]
    os.makedirs(sys.argv[2], exist_ok=True)
    nt = int(sys.argv[3]) if len(sys.argv) > 3 else 6

    def f(k):
        try:
            return one(k, sys.argv[2])
        except Exception as e:
            return k, 'ERR ' + type(e).__name__
    with ThreadPoolExecutor(nt) as ex:
        for r in ex.map(f, kics):
            print(*r, flush=True)
