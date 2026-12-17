#!/usr/bin/env python3
"""Field-wide archival spectroscopy / photometry fetch for the Kepler field (free GitHub runner).

The cloud sessions cannot reach DACE, IA2 or the ASAS-SN API, so this runs on a runner. It needs no
target list for the spectroscopy part: it downloads what the archives hold for the whole Kepler field,
and the cross-match with any candidate list is done offline elsewhere.

  dace    DACE public spectroscopy (HARPS, HARPS-N, SOPHIE, CORALIE, ESPRESSO ...), anonymous public
          mode: frame metadata for a grid of cones covering the field, then the public RV time series
          of every object found.
  ia2     IA2 TNG archive (HARPS-N), anonymous TAP: lists the tables, then science frames in the field box.
  sophie  one HEAD-style probe of the OHP SOPHIE archive (records the HTTP status; SOPHIE RVs come via DACE).
  asassn  ASAS-SN Sky Patrol v2 light curves for an optional coordinate file (columns row,ra,dec; no names).

Usage: arch_fetch.py OUTDIR STEP [STEP ...] [--coords FILE]
Prints only counts and statuses; per-object results go to OUTDIR.
"""
import argparse, csv, io, json, os, sys, time, traceback, urllib.parse, urllib.request

FIELD = dict(ra0=279.5, ra1=302.5, dec0=36.0, dec1=53.0)   # Kepler field box (deg), generous
IA2 = 'https://archives.ia2.inaf.it/vo/tap/projects'


def log(*a):
    print(*a, flush=True)


def get(url, timeout=60, data=None, tries=3):
    last = None
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, data=data, timeout=timeout) as r:
                return r.status, r.read()
        except urllib.error.HTTPError as e:
            return e.code, e.read()[:2000]
        except Exception as e:
            last = e
            time.sleep(3 * (i + 1))
    raise last


def tap(base, q, timeout=300):
    """Synchronous ADQL query. The endpoint is BASE/sync (the HARPS pilot called BASE itself and got
    the service's HTML home page back)."""
    d = urllib.parse.urlencode({'REQUEST': 'doQuery', 'LANG': 'ADQL', 'FORMAT': 'csv', 'QUERY': q}).encode()
    return get(base.rstrip('/') + '/sync', timeout=timeout, data=d)


def cones():
    """Cone centres (radius 1.6 deg) on a 2-deg grid over the field box."""
    out, dec = [], FIELD['dec0'] + 1.0
    while dec < FIELD['dec1']:
        import math
        step = 2.0 / max(math.cos(math.radians(dec)), 0.3)
        ra = FIELD['ra0'] + step / 2
        while ra < FIELD['ra1']:
            out.append((ra, dec))
            ra += step
        dec += 2.0
    return out


def step_dace(out):
    from astropy.coordinates import SkyCoord, Angle
    import astropy.units as u
    from dace_query.spectroscopy import Spectroscopy
    os.makedirs(f'{out}/dace', exist_ok=True)
    frames, nerr = {}, 0
    for k, (ra, dec) in enumerate(cones()):
        try:
            r = Spectroscopy.query_region(SkyCoord(ra * u.deg, dec * u.deg), Angle(1.6, u.deg), limit=100000,
                                          output_format='pandas')
            for _, row in r.iterrows():
                key = row.get('file_rootpath', None) or f'{k}_{_}'
                frames[key] = row.to_dict()
        except Exception as e:
            nerr += 1
            log(f'dace cone {k}: {type(e).__name__}')
    log(f'dace: {len(frames)} frames, {nerr} cone errors')
    if not frames:
        return
    import pandas as pd
    df = pd.DataFrame(list(frames.values()))
    df.to_csv(f'{out}/dace/frames.csv.gz', index=False)
    namecol = next((c for c in ('obj_id_catname', 'obj_id_daceid', 'obj_id') if c in df.columns), None)
    log(f'dace: frame columns {list(df.columns)[:50]}')
    if namecol is None:
        return
    names = sorted(set(str(x) for x in df[namecol].dropna()))
    log(f'dace: {len(names)} objects with frames; fetching public RV time series')
    ok = 0
    for n in names:
        try:
            ts = Spectroscopy.get_timeseries(n, sorted_by_instrument=False, output_format='pandas')
            if ts is not None and len(ts):
                safe = ''.join(ch if ch.isalnum() or ch in '-_.+' else '_' for ch in n)[:80]
                ts.to_csv(f'{out}/dace/ts_{safe}.csv.gz', index=False)
                ok += 1
        except Exception as e:
            log(f'dace ts: {type(e).__name__}')
    log(f'dace: {ok} objects with RV time series')


def step_ia2(out):
    os.makedirs(f'{out}/ia2', exist_ok=True)
    st, b = tap(IA2, "select schema_name, table_name, description from TAP_SCHEMA.tables")
    open(f'{out}/ia2/tables.csv', 'wb').write(b)
    txt = b.decode('utf-8', 'replace')
    log(f'ia2 tables: HTTP {st}, {len(txt.splitlines())} lines, html={txt.lstrip().startswith("<")}')
    if st in (401, 403):
        log('ia2: authentication required for TAP (anonymous access refused)')
        return
    tabs = [r.get('table_name', '') for r in csv.DictReader(io.StringIO(txt))]
    want = [t for t in tabs if any(k in t.lower() for k in ('tng', 'harps', 'hn', 'giano'))]
    log(f'ia2 candidate tables: {want[:20]}')
    for t in want[:8]:
        st, b = tap(IA2, f"select column_name from TAP_SCHEMA.columns where table_name='{t}'")
        cols = [c.strip().strip('"') for c in b.decode('utf-8', 'replace').splitlines()[1:]]
        open(f'{out}/ia2/cols_{t.replace(".", "_")}.txt', 'w').write('\n'.join(cols))
        lc = {c.lower(): c for c in cols}
        ra = next((lc[c] for c in ('s_ra', 'ra', 'ra_deg', 'ra_targ', 'tel_targ_alpha') if c in lc), None)
        de = next((lc[c] for c in ('s_dec', 'dec', 'dec_deg', 'dec_targ', 'tel_targ_delta') if c in lc), None)
        if not (ra and de):
            log(f'ia2 {t}: no ra/dec columns among {len(cols)}')
            continue
        q = (f"select * from {t} where {ra} between {FIELD['ra0']} and {FIELD['ra1']} "
             f"and {de} between {FIELD['dec0']} and {FIELD['dec1']}")
        st, b = tap(IA2, q, timeout=900)
        open(f'{out}/ia2/rows_{t.replace(".", "_")}.csv', 'wb').write(b)
        log(f'ia2 {t}: HTTP {st}, {max(0, b.count(chr(10).encode()) - 1)} rows')


def step_sophie(out):
    os.makedirs(f'{out}/sophie', exist_ok=True)
    for u in ('https://atlas.obs-hp.fr/sophie/', 'http://atlas.obs-hp.fr/sophie/'):
        try:
            st, b = get(u, timeout=30, tries=1)
            log(f'sophie {u}: HTTP {st}, {len(b)} bytes')
        except Exception as e:
            log(f'sophie {u}: {type(e).__name__}')


ASAS_WANT = ['asas_sn_id', 'ra_deg', 'dec_deg']


def asassn_cone(client, ra, dec, radius_deg):
    """The client checks requested columns against the schema the server reports; the default column list
    (master_list asks for 'catalog_sources') fails that check since Dec 2026. Use stellar_main with columns
    that the reported schema holds, falling back to master_list."""
    last = None
    for cat in ('stellar_main', 'master_list'):
        try:
            names = list(client.catalogs.__dict__[cat]['col_names'])
        except Exception:
            names = []
        cols = [c for c in ASAS_WANT if c in names] or ['asas_sn_id']
        try:
            lcs = client.cone_search(ra_deg=ra, dec_deg=dec, radius=radius_deg, units='deg', catalog=cat,
                                     cols=cols, download=True, threads=1)
            return lcs, cat
        except ValueError as e:
            last = e
    raise last


def step_asassn(out, coords):
    os.makedirs(f'{out}/asassn', exist_ok=True)
    if not coords:
        log('asassn: no --coords file'); return
    from pyasassn.client import SkyPatrolClient
    client = SkyPatrolClient()
    rows = list(csv.DictReader(open(coords)))
    ok = 0
    for r in rows:
        try:
            lcs, cat = asassn_cone(client, float(r['ra']), float(r['dec']), 8.0 / 3600)
            if lcs is not None and len(lcs.data):
                lcs.data.to_csv(f"{out}/asassn/{r['row']}.csv.gz", index=False)
                try:
                    lcs.catalog_info.to_csv(f"{out}/asassn/{r['row']}_cat.csv", index=False)
                except Exception:
                    pass
                ok += 1
        except Exception as e:
            log(f'asassn row: {type(e).__name__}: {str(e)[:120]}')
    log(f'asassn: {ok}/{len(rows)} positions with light curves')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('out')
    ap.add_argument('steps', nargs='+')
    ap.add_argument('--coords', default='')
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    for s in a.steps:
        t0 = time.time()
        try:
            {'dace': lambda: step_dace(a.out), 'ia2': lambda: step_ia2(a.out), 'sophie': lambda: step_sophie(a.out),
             'asassn': lambda: step_asassn(a.out, a.coords)}[s]()
        except Exception:
            traceback.print_exc()
        log(f'step {s}: {time.time() - t0:.0f} s')


if __name__ == '__main__':
    sys.exit(main())
