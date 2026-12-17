#!/usr/bin/env python3
"""Gaia wobble pilot, step 1: fetch Gaia DR3 and DR4 astrometry, binarity and RV rows for a KIC list.

Runs on a free GitHub runner (the cloud sessions cannot reach the Gaia or NASA archives).
Input: data/lists/gaia_pilot_targets.csv (kic, group, period_d, note).
Output (all in $OUT): kic_coords.csv, dr3_cone4.csv (every DR3 source within 4" of each KIC position),
dr3_nss_*.csv, dr4_* tables for the matched sources, dr4_columns.csv (column descriptions), log lines.
Analysis is done separately (tools/gaia/gaia_wobble.py) so the archive is queried once.
"""
import csv, io, os, sys, time, urllib.parse, urllib.request

import numpy as np
import pandas as pd
from astropy.table import Table

OUT = os.environ.get('OUT', '/tmp/out')
TARGETS = sys.argv[1] if len(sys.argv) > 1 else 'data/lists/gaia_pilot_targets.csv'
EXO = 'https://exoplanetarchive.ipac.caltech.edu/TAP/sync?'
os.makedirs(OUT, exist_ok=True)


def log(*a):
    print(*a, flush=True)


def exo(adql):
    url = EXO + urllib.parse.urlencode({'query': adql, 'format': 'csv'})
    for i in range(4):
        try:
            return urllib.request.urlopen(url, timeout=600).read().decode()
        except Exception as e:  # network hiccups: retry with backoff
            log('exoplanet archive retry', i, e)
            time.sleep(10 * (i + 1))
    raise RuntimeError('exoplanet archive failed')


ESA = 'https://gea.esac.esa.int/tap-server/tap/sync'
# The archive's table-upload route was failing (HTTP 408/500) on 2026-12-17, while plain queries answered in ~1.5 s,
# so everything here is plain queries: one cone per star, then "source_id in (...)" lists.


def gaia(adql, tries=4):
    """Plain synchronous ADQL query (POST, form-encoded; no table upload). Returns an astropy Table or None."""
    data = urllib.parse.urlencode({'REQUEST': 'doQuery', 'LANG': 'ADQL', 'FORMAT': 'votable', 'QUERY': adql}).encode()
    for i in range(tries):
        try:
            raw = urllib.request.urlopen(urllib.request.Request(ESA, data=data), timeout=300).read()
            return Table.read(io.BytesIO(raw), format='votable')
        except Exception as e:
            log(f'gaia try {i}: {type(e).__name__}: {str(e)[:300]} | {adql[:120]}')
            time.sleep(5 * (i + 1) ** 2)
    return None


def save(t, name):
    """Write an astropy Table (or None) to OUT/name as CSV; None/empty still leaves a marker line in the log."""
    if t is None:
        log('save: nothing for', name)
        return
    path = os.path.join(OUT, name)
    if hasattr(t, 'to_csv'):
        t.to_csv(path, index=False)
    else:
        t.write(path, format='csv', overwrite=True)
    log('saved', name, len(t), 'rows')


def by_ids(tmpl, ids, chunk=400):
    """Run tmpl.format(ids='1,2,3') over chunks of ids and stack the results."""
    parts, failed = [], 0
    for lo in range(0, len(ids), chunk):
        r = gaia(tmpl.format(ids=','.join(str(int(x)) for x in ids[lo:lo + chunk])))
        if r is None:
            failed += 1
            log('chunk failed', lo)
        elif len(r):
            parts.append(r.to_pandas())
    if parts:
        df = pd.concat(parts, ignore_index=True)  # pandas: chunks may disagree on masked dtypes
        df.columns = [str(c).lower() for c in df.columns]   # the archive returns e.g. SOURCE_ID
        return df
    return None if failed else pd.DataFrame()


# 1. KIC positions and magnitudes (DR25 stellar table)
tg = list(csv.DictReader(open(TARGETS)))
kics = sorted({int(r['kic']) for r in tg})
log('targets', len(tg), 'stars', len(kics))
txt = exo("select kepid, ra, dec, kepmag, teff, logg, radius, mass from keplerstellar "
          "where st_delivname='q1_q17_dr25_stellar'")
st = {int(r['kepid']): r for r in csv.DictReader(io.StringIO(txt))}
rows = [(k, float(st[k]['ra']), float(st[k]['dec']), float(st[k]['kepmag'] or 'nan')) for k in kics if k in st]
log('with DR25 coordinates', len(rows), 'missing', len(kics) - len(rows))
with open(os.path.join(OUT, 'kic_coords.csv'), 'w') as f:
    w = csv.writer(f)
    w.writerow(['kic', 'ra', 'dec', 'kepmag', 'teff', 'logg', 'radius', 'mass'])
    for k in kics:
        if k in st:
            r = st[k]
            w.writerow([k, r['ra'], r['dec'], r['kepmag'], r['teff'], r['logg'], r['radius'], r['mass']])

# 2. DR3 cone, 4 arcsec (one Kepler pixel) around each KIC position
DR3COLS = ('source_id, ra, dec, phot_g_mean_mag, bp_rp, parallax, parallax_over_error, pmra, pmdec, ruwe, '
           'astrometric_excess_noise, astrometric_excess_noise_sig, astrometric_params_solved, '
           'visibility_periods_used, ipd_frac_multi_peak, ipd_gof_harmonic_amplitude, ipd_frac_odd_win, '
           'duplicated_source, non_single_star, radial_velocity, radial_velocity_error, rv_nb_transits, '
           'rv_chisq_pvalue, rv_renormalised_gof, rv_amplitude_robust, rv_expected_sig_to_noise, grvs_mag, '
           'rv_template_teff, phot_bp_rp_excess_factor, phot_variable_flag')
from concurrent.futures import ThreadPoolExecutor


def cone1(row):
    k, ra, dec, kp = row
    q = (f"select {k} as kic, {kp if np.isfinite(kp) else 'NULL'} as kepmag, {DR3COLS}, "
         f"DISTANCE(POINT({ra}, {dec}), POINT(ra, dec))*3600 as sep from gaiadr3.gaia_source "
         f"where 1=CONTAINS(POINT(ra, dec), CIRCLE({ra}, {dec}, {4.0 / 3600}))")
    return gaia(q)


if os.environ.get('CONE_CSV'):
    # reuse a saved cone table (the 4,052 per-star cone queries take ~70 min on a free runner)
    cone = pd.read_csv(os.environ['CONE_CSV'])
    log('cone table from', os.environ['CONE_CSV'], len(cone), 'rows')
else:
    t0 = time.time()
    with ThreadPoolExecutor(int(os.environ.get('THREADS', '10'))) as ex:
        res = list(ex.map(cone1, rows))
    bad = [r[0] for r, t in zip(rows, res) if t is None]
    log(f'cones: {len(rows)} in {time.time() - t0:.0f}s, failed {len(bad)}: {bad[:20]}')
    frames = [t.to_pandas() for t in res if t is not None and len(t)]
    if not frames:
        sys.exit('no DR3 cone')
    cone = pd.concat(frames, ignore_index=True)
# the archive returns SOURCE_ID upper-case (run 49984354499 crashed on cone.source_id); use lower-case names
cone.columns = [str(c).lower() for c in cone.columns]
cone.to_csv(os.path.join(OUT, 'dr3_cone4.csv'), index=False)
log('saved dr3_cone4.csv', len(cone), 'rows')

# best match per KIC: closest source with |G - Kp| < 2 (fallback: closest); kept here only to choose the
# ids passed to the NSS and DR4 queries. The analysis script re-derives the match with the same rule.
G = pd.to_numeric(cone.phot_g_mean_mag, errors='coerce')
dm = (G - pd.to_numeric(cone.kepmag, errors='coerce')).abs()
cone['score'] = pd.to_numeric(cone.sep, errors='coerce') + np.where(dm < 2, 0.0, 10.0)
best = cone.sort_values('score').groupby('kic').head(1)
all3 = sorted({int(x) for x in cone.source_id})
log('matched', len(best), 'of', len(rows), '; DR3 ids in cones', len(all3))

# 3. DR3 non-single-star tables
for tbl in ('nss_two_body_orbit', 'nss_acceleration_astro', 'nss_non_linear_spectro', 'nss_vim_fl'):
    save(by_ids(f"select * from gaiadr3.{tbl} where source_id in ({{ids}})", all3), f'dr3_{tbl}.csv')
# DR3 variability (eclipsing binary / planetary transit classification)
save(by_ids("select * from gaiadr3.vari_classifier_result where source_id in ({ids})", all3),
     'dr3_vari_classifier_result.csv')

# 4. DR4: column descriptions first (a new release; the analysis reads names from here)
dr4_tables = ['dr3_neighbourhood', 'gaia_source', 'nss_two_body_orbit', 'nss_acceleration_astro',
              'nss_non_linear_spectro', 'nss_multiplicity', 'nss_masses', 'nss_multiple_orbits',
              'gaia_exoplanet_candidates', 'vari_rad_vel_statistics', 'rvs_two_body_orbit',
              'rv_combined_orbital_solutions', 'rv_constrained_single_systems', 'vari_eclipsing_binary',
              'vari_planetary_transit', 'nss_resolved_pair', 'optical_pair', 'resolved_pair_orbit',
              'all_source_flags', 'all_source_astrometry', 'astrometric_satellite_detections']
inlist = ', '.join(f"'gaiadr4.{t}'" for t in dr4_tables)
coldesc = gaia(f"select table_name, column_name, datatype, unit, description from tap_schema.columns "
               f"where table_name in ({inlist})")
save(coldesc, 'dr4_columns.csv')
tdesc = gaia("select table_name, description from tap_schema.tables where schema_name = 'gaiadr4'")
save(tdesc, 'dr4_tables.csv')
cn = {}
if coldesc is not None:
    for r in coldesc:
        cn.setdefault(str(r['table_name']).split('.')[-1], []).append(str(r['column_name']))
nb = cn.get('dr3_neighbourhood', [])
c3 = next((c for c in nb if 'dr3' in c.lower() and 'source_id' in c.lower()), None)
c4 = next((c for c in nb if 'dr4' in c.lower() and 'source_id' in c.lower()), None)
if c4 is None and c3 and c3 != 'source_id' and 'source_id' in nb:
    c4 = 'source_id'   # the published gaiadr4.dr3_neighbourhood names the DR4 id plain source_id (and dr3_source_id)
log('dr3_neighbourhood columns', nb, '->', c3, c4)
ids4 = []
if c3 and c4:
    nbt = by_ids(f"select * from gaiadr4.dr3_neighbourhood where {c3} in ({{ids}})", all3)
    save(nbt, 'dr4_dr3_neighbourhood.csv')
    if nbt is not None and len(nbt):
        ids4 = sorted({int(x) for x in nbt[c4.lower()]})
if not ids4:
    log('no DR3->DR4 neighbourhood ids; DR4 tables skipped')
log('DR4 ids', len(ids4))
if ids4:
    save(by_ids("select * from gaiadr4.gaia_source where source_id in ({ids})", ids4, 200), 'dr4_gaia_source.csv')
    for tbl in dr4_tables[2:]:
        if tbl in ('all_source_astrometry',):
            continue  # epoch-level table: leads only, below
        cols4 = cn.get(tbl, [])
        if cols4 and 'source_id' not in cols4:
            log('skip', tbl, '(no source_id column):', cols4[:12])
            continue
        save(by_ids(f"select * from gaiadr4.{tbl} where source_id in ({{ids}})", ids4), f'dr4_{tbl}.csv')
log('done')
