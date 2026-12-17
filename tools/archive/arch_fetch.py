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


def cones(radius=1.6, step=2.0):
    """Cone centres on a grid of spacing STEP (deg on the sky) that runs from one box edge past the other, so
    every point of the box is within STEP/sqrt(2) < RADIUS of a centre, corners included."""
    import math
    out, dec = [], FIELD['dec0']
    while dec <= FIELD['dec1'] + step:
        dra = step / max(math.cos(math.radians(min(abs(dec) + step, 89.0))), 0.05)
        ra = FIELD['ra0']
        while ra <= FIELD['ra1'] + dra:
            out.append((ra, dec, radius))
            ra += dra
        dec += step
    return out


def _region(Spectroscopy, ra, dec, rad, limit=10000, depth=0):
    """query_region with the server's 10 000-row cap: a cone that comes back full is split into four."""
    from astropy.coordinates import SkyCoord, Angle
    import astropy.units as u
    import math
    r = Spectroscopy.query_region(SkyCoord(ra * u.deg, dec * u.deg), Angle(rad, u.deg), limit=limit,
                                  output_format='pandas')
    if len(r) < limit or depth >= 4:
        if len(r) >= limit:
            log('dace: a cone is still full at the finest split; some frames may be missing')
        return [r]
    h = rad / math.sqrt(2)
    c = max(math.cos(math.radians(dec)), 0.05)
    out = []
    for sx in (-1, 1):
        for sy in (-1, 1):
            out += _region(Spectroscopy, ra + sx * h / 2 / c, dec + sy * h / 2, h, limit, depth + 1)
    return out


def _safe(name):
    import hashlib
    base = ''.join(ch if ch.isalnum() or ch in '-_.+' else '_' for ch in name)[:60]
    return base + '_' + hashlib.sha1(name.encode()).hexdigest()[:8]


def step_dace(out):
    import pandas as pd
    from dace_query.spectroscopy import Spectroscopy
    os.makedirs(f'{out}/dace', exist_ok=True)
    parts, nerr = [], 0
    for ra, dec, rad in cones():
        try:
            parts += _region(Spectroscopy, ra, dec, rad)
        except Exception as e:
            nerr += 1
            log(f'dace cone: {type(e).__name__}')
    parts = [p for p in parts if p is not None and len(p)]
    log(f'dace: {sum(len(p) for p in parts)} rows before dedupe, {nerr} cone errors')
    if not parts:
        return
    df = pd.concat(parts, ignore_index=True)
    key = [c for c in ('file_rootpath', 'file_name', 'obj_id_daceid', 'ins_name', 'obj_date_bjd') if c in df.columns]
    df = df.astype({c: str for c in key}).drop_duplicates(subset=key or None)
    df.to_csv(f'{out}/dace/frames.csv.gz', index=False)
    log(f'dace: {len(df)} frames; columns {list(df.columns)[:60]}')
    names = set()
    for c in ('obj_id_catname', 'obj_id_daceid'):
        if c in df.columns:
            names |= {str(x) for x in df[c].dropna() if str(x) not in ('', 'nan', 'None')}
    log(f'dace: {len(names)} object names with frames; fetching public RV time series')
    ok = 0
    for n in sorted(names):
        try:
            ts = Spectroscopy.get_timeseries(n, sorted_by_instrument=False, output_format='pandas')
            if ts is not None and len(ts):
                ts.to_csv(f'{out}/dace/ts_{_safe(n)}.csv.gz', index=False)
                ok += 1
        except Exception as e:
            log(f'dace ts: {type(e).__name__}')
    log(f'dace: {ok} names with RV time series')


def _csv_rows(st, b):
    txt = b.decode('utf-8', 'replace')
    if st != 200 or txt.lstrip().startswith('<'):
        return None
    return list(csv.DictReader(io.StringIO(txt)))


def step_ia2(out):
    import re
    os.makedirs(f'{out}/ia2', exist_ok=True)
    st, b = tap(IA2, "select schema_name, table_name from TAP_SCHEMA.tables")
    open(f'{out}/ia2/tables.csv', 'wb').write(b)
    rows = _csv_rows(st, b)
    log(f'ia2 tables: HTTP {st}, parsed={rows is not None}, n={len(rows or [])}')
    if st in (401, 403):
        log('ia2: authentication required for TAP (anonymous access refused)')
    if not rows:
        return
    tabs = [r.get('table_name', '') for r in rows]
    tok = lambda t: set(re.split(r'[^a-z0-9]+', t.lower()))
    want = [t for t in tabs if tok(t) & {'tng', 'harps', 'harpsn', 'harps_n', 'giano'} or 'harps' in t.lower()]
    log(f'ia2 candidate tables: {want}')
    for t in want:
        if not re.fullmatch(r'[A-Za-z0-9_.]+', t):
            log('ia2: skipped a table with an unusual name'); continue
        st, b = tap(IA2, f"select column_name from TAP_SCHEMA.columns where table_name='{t}'")
        crow = _csv_rows(st, b) or []
        cols = [r.get('column_name', '') for r in crow]
        open(f'{out}/ia2/cols_{t.replace(".", "_")}.txt', 'w').write('\n'.join(cols))
        lc = {c.lower(): c for c in cols}
        ra = next((lc[c] for c in ('s_ra', 'ra', 'ra_deg', 'ra_targ', 'tel_targ_alpha') if c in lc), None)
        de = next((lc[c] for c in ('s_dec', 'dec', 'dec_deg', 'dec_targ', 'tel_targ_delta') if c in lc), None)
        if not (ra and de):
            log(f'ia2 {t}: no ra/dec columns among {len(cols)}')
            continue
        q = (f'select * from {t} where "{ra}" between {FIELD["ra0"]} and {FIELD["ra1"]} '
             f'and "{de}" between {FIELD["dec0"]} and {FIELD["dec1"]}')
        st, b = tap(IA2, q, timeout=900)
        open(f'{out}/ia2/rows_{t.replace(".", "_")}.csv', 'wb').write(b)
        r = _csv_rows(st, b)
        log(f'ia2 {t}: HTTP {st}, rows={len(r) if r is not None else "unparsed"}')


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
    with open(coords) as fh:
        rows = list(csv.DictReader(fh))
    ok = 0
    for r in rows:
        try:
            lcs, cat = asassn_cone(client, float(r['ra']), float(r['dec']), 8.0 / 3600)
            if lcs is not None and len(lcs.data):
                rid = str(int(r['row']))
                lcs.data.to_csv(f"{out}/asassn/{rid}.csv.gz", index=False)
                try:
                    lcs.catalog_info.reset_index(drop=False).to_csv(f"{out}/asassn/{rid}_cat.csv", index=False)
                except Exception:
                    pass
                ok += 1
        except Exception as e:
            log(f'asassn row: {type(e).__name__}')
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
        except Exception as e:  # type only: messages can carry object names or positions
            log(f'step {s} failed: {type(e).__name__}')
        log(f'step {s}: {time.time() - t0:.0f} s')


if __name__ == '__main__':
    sys.exit(main())
