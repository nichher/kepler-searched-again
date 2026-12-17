#!/usr/bin/env python3
"""ZTF / ASAS-SN pilot: download ground-based light curves for a list of Kepler stars.

Runs on a free GitHub runner (the cloud sessions cannot reach IRSA or ASAS-SN). For each row of
--targets (columns kic, ra, dec) it saves
  OUT/ztf/<kic>.csv     every ZTF PSF-photometry point within --radius arcsec (IRSA light-curve API,
                        all public data releases, bands g, r, i; columns as IRSA returns them)
  OUT/asassn/<kic>.csv  every ASAS-SN Sky Patrol v2 point within --radius arcsec (pyasassn client)
and OUT/fetch_log.csv with one line per star and source (status, number of points, seconds).
Nothing is filtered here; ground_check.py does the analysis.
"""
import argparse
import sys, csv, os, sys, time, traceback, urllib.parse, urllib.request

IRSA = 'https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves'


def get(url, tries=5, timeout=180):
    for i in range(tries):
        try:
            return urllib.request.urlopen(url, timeout=timeout).read()
        except Exception:
            if i == tries - 1:
                raise
            time.sleep(5 * (i + 1))


def ztf(ra, dec, radius_arcsec):
    q = {'POS': f'CIRCLE {ra} {dec} {radius_arcsec / 3600.0:.6f}', 'BANDNAME': 'g,r,i', 'FORMAT': 'csv'}
    return get(IRSA + '?' + urllib.parse.urlencode(q)).decode()


def asassn_client():
    from pyasassn.client import SkyPatrolClient
    c = SkyPatrolClient()
    # print what the server says its catalogs hold, so a schema change shows in the job log
    try:
        for name in ('master_list', 'stellar_main'):
            df = c.catalogs.__dict__.get(name)
            cols = list(df['col_names']) if df is not None and 'col_names' in df else None
            print(f'ASAS-SN schema {name}: {cols if cols is None else cols[:40]}', file=sys.stderr)
        print(f'ASAS-SN catalogs: {sorted(k for k in c.catalogs.__dict__ if k != "counts")}', file=sys.stderr)
    except Exception as e:
        print(f'ASAS-SN schema print failed: {e!r}', file=sys.stderr)
    return c


WANT = ['asas_sn_id', 'ra_deg', 'dec_deg']


def asassn(client, ra, dec, radius_arcsec):
    """Cone search with light curves. The client's default master_list column list asks for 'catalog_sources',
    which the server no longer reports (Dec 2026), so the client raises 'not a column name' before asking.
    Ask stellar_main (no extra column appended) for the columns its reported schema holds; fall back to
    master_list with the same rule. Returns (light curves, catalog index)."""
    last = None
    for cat in ('stellar_main', 'master_list'):
        try:
            names = list(client.catalogs.__dict__[cat]['col_names'])
        except Exception:
            names = []
        cols = [c for c in WANT if c in names] or ['asas_sn_id']
        try:
            lcs = client.cone_search(ra_deg=ra, dec_deg=dec, radius=radius_arcsec / 3600.0, units='deg',
                                     catalog=cat, cols=cols, download=True, threads=1)
        except ValueError as e:
            last = e
            continue
        if lcs is None:
            return None, None
        return lcs.data, getattr(lcs, 'catalog_info', None)
    raise last


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--targets', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--radius', type=float, default=3.0)
    ap.add_argument('--radius-asassn', type=float, default=8.0, help='arcsec (ASAS-SN pixels are 8 arcsec)')
    ap.add_argument('--no-asassn', action='store_true')
    ap.add_argument('--no-ztf', action='store_true')
    ap.add_argument('--only', default='', help='comma-separated KICs')
    a = ap.parse_args()
    os.makedirs(f'{a.out}/ztf', exist_ok=True)
    os.makedirs(f'{a.out}/asassn', exist_ok=True)
    rows = list(csv.DictReader(open(a.targets)))
    if a.only:
        keep = {int(x) for x in a.only.split(',')}
        rows = [r for r in rows if int(r['kic']) in keep]
    client, cerr = None, ''
    if not a.no_asassn:
        try:
            client = asassn_client()
        except Exception as e:
            cerr = f'client: {type(e).__name__}: {e}'.replace(',', ';').replace('\n', ' ')[:300]
            traceback.print_exc()
    log = open(f'{a.out}/fetch_log.csv', 'w')
    log.write('kic,source,status,n,seconds,detail\n')
    for r in rows:
        kic, ra, dec = int(r['kic']), float(r['ra']), float(r['dec'])
        t0 = time.time()
        if not a.no_ztf:
            try:
                txt = ztf(ra, dec, a.radius)
                open(f'{a.out}/ztf/{kic}.csv', 'w').write(txt)
                n = max(0, txt.count('\n') - 1)
                log.write(f'{kic},ztf,ok,{n},{time.time()-t0:.1f},\n')
            except Exception as e:
                msg = f'{type(e).__name__}: {e}'.replace(',', ';').replace('\n', ' ')[:200]
                log.write(f'{kic},ztf,error,0,{time.time()-t0:.1f},{msg}\n')
        log.flush()
        if a.no_asassn:
            continue
        t0 = time.time()
        if client is None:
            log.write(f'{kic},asassn,error,0,0,{cerr}\n'); continue
        try:
            df, idx = asassn(client, ra, dec, a.radius_asassn)
            if idx is not None:
                idx.reset_index(drop=False).to_csv(f'{a.out}/asassn/{kic}_index.csv', index=False)
            if df is None or len(df) == 0:
                log.write(f'{kic},asassn,none,0,{time.time()-t0:.1f},\n')
            else:
                df.to_csv(f'{a.out}/asassn/{kic}.csv', index=False)
                log.write(f'{kic},asassn,ok,{len(df)},{time.time()-t0:.1f},\n')
        except Exception as e:
            msg = f'{type(e).__name__}: {e}'.replace(',', ';').replace('\n', ' ')[:300]
            log.write(f'{kic},asassn,error,0,{time.time()-t0:.1f},{msg}\n')
            traceback.print_exc()
        log.flush()
    log.close()


if __name__ == '__main__':
    sys.exit(main())
