#!/usr/bin/env python3
"""Weirdness-search pilot: download Kepler long-cadence light curves and keep a small per-star cache.

For each KIC: list and fetch its *_llc.fits files from STScI's public S3 mirror of MAST (same source and
KEPLERID check as the main search), keep TIME, PDCSAP_FLUX, SAP_FLUX, SAP_QUALITY and the quarter of every
cadence in CACHE/<kic>.npz (float32/int32, about 1 MB a star), then delete the FITS files.
A star already cached is skipped, so a run can be restarted.

Usage: weird_fetch.py --list FILE [--start 1 --count N] [--kics 1,2,3] --cache DIR [--workers 8]
Prints one status line per star: kic status n_files seconds
"""
import argparse, os, re, shutil, sys, tempfile, time
import urllib.error, urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed

import numpy as np

S3 = 'https://stpubdata.s3.amazonaws.com'


def _get(url, tries=6):
    for i in range(tries):
        try:
            return urllib.request.urlopen(url, timeout=60).read()
        except urllib.error.HTTPError as e:
            if e.code < 500 or i == tries - 1:
                raise
        except (urllib.error.URLError, TimeoutError, ConnectionError, OSError):
            if i == tries - 1:
                raise
        time.sleep(min(60, 2 ** i) + 0.1 * i)


def fetch_cache(kic, cache, threads=4):
    from astropy.io import fits
    out = os.path.join(cache, f'{kic}.npz')
    if os.path.exists(out):
        return 'cached', -1
    kp = f'{kic:09d}'
    pre = f'kepler/public/lightcurves/{kp[:4]}/{kp}/'
    xml = _get(f'{S3}/?list-type=2&prefix={pre}').decode()
    if '<IsTruncated>false</IsTruncated>' not in xml:
        raise IOError('S3 listing truncated or malformed')
    keys = sorted(set(re.findall(rf'<Key>({re.escape(pre)}kplr{kp}-\d+_llc\.fits)</Key>', xml)))
    if not keys:
        return 'no-files', 0
    d = tempfile.mkdtemp(prefix=f'w{kic}_')
    try:
        def one(k):
            p = os.path.join(d, os.path.basename(k))
            with open(p, 'wb') as f:
                f.write(_get(f'{S3}/{k}'))
            with fits.open(p, memmap=False) as h:
                if int(h[0].header.get('KEPLERID', -1)) != kic:
                    raise IOError(f'{os.path.basename(k)}: KEPLERID mismatch')
                q = int(h[0].header.get('QUARTER', -1))
                t = h[1].data
                return (np.asarray(t['TIME'], float), np.asarray(t['PDCSAP_FLUX'], float),
                        np.asarray(t['SAP_FLUX'], float), np.asarray(t['SAP_QUALITY'], np.int64),
                        np.full(len(t), q, np.int32))
        with ThreadPoolExecutor(max(1, threads)) as ex:
            parts = list(ex.map(one, keys))
    finally:
        shutil.rmtree(d, ignore_errors=True)
    t, pdc, sap, qual, quarter = (np.concatenate(x) for x in zip(*parts))
    o = np.argsort(t)
    np.savez_compressed(out + '.tmp.npz', time=t[o].astype(np.float64), pdc=pdc[o].astype(np.float32),
                        sap=sap[o].astype(np.float32), qual=qual[o].astype(np.int32), quarter=quarter[o])
    os.replace(out + '.tmp.npz', out)
    return 'ok', len(keys)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--list'); ap.add_argument('--start', type=int, default=1); ap.add_argument('--count', type=int)
    ap.add_argument('--kics', default='')
    ap.add_argument('--cache', required=True); ap.add_argument('--workers', type=int, default=8)
    ap.add_argument('--threads', type=int, default=4)
    a = ap.parse_args()
    kics = [int(x) for x in a.kics.split(',') if x.strip()]
    if a.list:
        lines = [l.split()[0] for l in open(a.list) if l.strip() and not l.startswith('#')]
        sel = lines[a.start - 1:(a.start - 1 + a.count) if a.count else None]
        kics += [int(x) for x in sel]
    os.makedirs(a.cache, exist_ok=True)

    def job(k):
        t0 = time.time()
        try:
            st, n = fetch_cache(k, a.cache, a.threads)
        except Exception as e:  # noqa: BLE001 - one bad star must not stop a batch
            st, n = ('error:' + f'{type(e).__name__}:{e}'.replace(' ', '_'))[:160], 0
        return k, st, n, time.time() - t0
    with ThreadPoolExecutor(a.workers) as ex:
        for f in as_completed([ex.submit(job, k) for k in kics]):
            k, st, n, dt = f.result()
            print(k, st, n, f'{dt:.1f}', flush=True)


if __name__ == '__main__':
    sys.exit(main())
