"""Download only the Kepler long-cadence quarter file(s) covering given times. Usage: qfetch.py LIST.csv OUTDIR
LIST.csv has columns kic,t. Writes OUTDIR/<kic>.npz in the weird_fetch format (time,pdc,sap,qual,quarter)."""
import csv, os, re, sys, tempfile, shutil, urllib.request, numpy as np
from concurrent.futures import ThreadPoolExecutor
S3 = 'https://stpubdata.s3.amazonaws.com'
QR = {0:(120.5,130.3),1:(131.5,165.0),2:(169.5,258.5),3:(260.2,349.5),4:(352.4,442.2),5:(443.5,538.2),6:(539.4,629.3),
      7:(630.2,719.6),8:(735.4,802.3),9:(808.5,905.9),10:(906.8,1000.3),11:(1001.2,1098.3),12:(1099.4,1182.0),
      13:(1182.7,1273.1),14:(1274.1,1371.3),15:(1373.0,1471.1),16:(1472.1,1558.0),17:(1559.2,1591.0)}
TS = {}   # file timestamp -> quarter, learned as files are read
def get(u, tries=5):
    for i in range(tries):
        try: return urllib.request.urlopen(u, timeout=60).read()
        except Exception:
            if i == tries - 1: raise
def one(kic, t, outdir):
    from astropy.io import fits
    out = os.path.join(outdir, f'{kic}.npz')
    if os.path.exists(out): return kic, 'cached'
    kp = f'{kic:09d}'; pre = f'kepler/public/lightcurves/{kp[:4]}/{kp}/'
    keys = sorted(set(re.findall(rf'<Key>({re.escape(pre)}kplr{kp}-(\d+)_llc\.fits)</Key>', get(f'{S3}/?list-type=2&prefix={pre}').decode())))
    want = [q for q, (a, b) in QR.items() if a - 0.5 <= t <= b + 0.5]
    d = tempfile.mkdtemp(); parts = []
    try:
        cand = [k for k, ts in keys if TS.get(ts) in want] or [k for k, ts in keys if ts not in TS]
        for k in cand:
            p = os.path.join(d, 'f.fits'); open(p, 'wb').write(get(f'{S3}/{k}'))
            with fits.open(p, memmap=False) as h:
                if int(h[0].header.get('KEPLERID', -1)) != kic: raise IOError('KEPLERID mismatch')
                q = int(h[0].header['QUARTER']); TS[re.search(r'-(\d+)_llc', k).group(1)] = q
                if q in want:
                    x = h[1].data
                    parts.append((np.asarray(x['TIME'], float), np.asarray(x['PDCSAP_FLUX'], float), np.asarray(x['SAP_FLUX'], float),
                                  np.asarray(x['SAP_QUALITY'], np.int64), np.full(len(x), q, np.int32)))
                    if len(parts) == len(want): break
        if not parts: return kic, 'no-quarter'
        c = [np.concatenate(v) for v in zip(*parts)]
        np.savez(out, time=c[0], pdc=c[1], sap=c[2], qual=c[3], quarter=c[4]); return kic, 'ok'
    finally:
        shutil.rmtree(d, ignore_errors=True)
if __name__ == '__main__':
    lst = [(int(r['kic']), float(r['t'])) for r in csv.DictReader(open(sys.argv[1]))]
    os.makedirs(sys.argv[2], exist_ok=True)
    def f(x):
        try: return one(x[0], x[1], sys.argv[2])
        except Exception as e: return x[0], 'ERR ' + repr(e)[:80]
    one(*lst[0], sys.argv[2]) if lst else None   # warm the timestamp table serially
    with ThreadPoolExecutor(6) as ex:
        for r in ex.map(f, lst[1:]): print(*r, flush=True)
