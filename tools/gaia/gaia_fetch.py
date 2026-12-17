#!/usr/bin/env python3
"""Gaia wobble pilot, step 1: fetch Gaia DR3 and DR4 astrometry, binarity and RV rows for a KIC list.

Runs on a free GitHub runner (the cloud sessions cannot reach the Gaia or NASA archives).
Input: data/lists/gaia_pilot_targets.csv (kic, group, period_d, note).
Output (all in $OUT): kic_coords.csv, dr3_cone4.csv (every DR3 source within 4" of each KIC position),
dr3_nss_*.csv, dr4_* tables for the matched sources, dr4_columns.csv (column descriptions), log lines.
Analysis is done separately (tools/gaia/gaia_wobble.py) so the archive is queried once.
"""
import csv, io, os, sys, time, traceback, urllib.parse, urllib.request

import numpy as np
from astropy.table import Table, vstack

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


from astroquery.gaia import Gaia  # noqa: E402
Gaia.ROW_LIMIT = -1


def gaia(adql, upload=None, name='t1', tries=3):
    """Run an async ADQL job, optionally with an uploaded astropy Table; return a Table or None."""
    for i in range(tries):
        try:
            if upload is not None:
                path = f'/tmp/upload_{name}.xml'
                upload.write(path, format='votable', overwrite=True)
                job = Gaia.launch_job_async(adql, upload_resource=path, upload_table_name=name, verbose=False)
            else:
                job = Gaia.launch_job_async(adql, verbose=False)
            return job.get_results()
        except Exception as e:
            log(f'gaia try {i}: {type(e).__name__}: {str(e)[:500]}')
            time.sleep(20 * (i + 1))
    return None


def save(tab, fname):
    if tab is None:
        log('NOT SAVED (query failed):', fname)
        return
    for c in tab.colnames:  # flatten masked/multidim columns for CSV
        if tab[c].ndim > 1:
            tab[c] = [str(list(v)) for v in tab[c]]
    tab.write(os.path.join(OUT, fname), format='csv', overwrite=True)
    log(f'{fname}: {len(tab)} rows, {len(tab.colnames)} cols')


# 1. KIC positions and magnitudes (DR25 stellar table)
tg = list(csv.DictReader(open(TARGETS)))
kics = sorted({int(r['kic']) for r in tg})
log('targets', len(tg), 'stars', len(kics))
txt = exo("select kepid, ra, dec, kepmag, teff, logg, radius, mass from keplerstellar "
          "where st_delivname='q1_q17_dr25_stellar'")
st = {int(r['kepid']): r for r in csv.DictReader(io.StringIO(txt))}
rows = [(k, float(st[k]['ra']), float(st[k]['dec']), float(st[k]['kepmag'] or 'nan')) for k in kics if k in st]
log('with DR25 coordinates', len(rows), 'missing', len(kics) - len(rows))
up = Table(rows=rows, names=('kic', 'ra', 'dec', 'kepmag'), dtype=('i8', 'f8', 'f8', 'f8'))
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
cols = ', '.join('g.' + c.strip() for c in DR3COLS.split(','))
q = (f"select t.kic, t.kepmag, {cols}, DISTANCE(POINT(t.ra, t.dec), POINT(g.ra, g.dec))*3600 as sep "
     f"from tap_upload.t1 as t join gaiadr3.gaia_source as g "
     f"on 1=CONTAINS(POINT(g.ra, g.dec), CIRCLE(t.ra, t.dec, 4.0/3600.0))")
cone = None
for lo in range(0, len(up), 3000):  # chunks keep each job small
    part = gaia(q, up[lo:lo + 3000], 't1')
    if part is None:
        log('cone chunk failed', lo)
        continue
    cone = part if cone is None else vstack([cone, part])
save(cone, 'dr3_cone4.csv')
if cone is None:
    sys.exit('no DR3 cone')

# best match per KIC: closest source with |G - Kp| < 2 (fallback: closest); kept here only to choose the
# ids passed to the NSS and DR4 queries. The analysis script re-derives the match with the same rule.
best = {}
for r in cone:
    k = int(r['kic'])
    g = float(r['phot_g_mean_mag']) if r['phot_g_mean_mag'] is not np.ma.masked else 99.0
    dm = abs(g - float(r['kepmag'])) if np.isfinite(r['kepmag']) else 0.0
    score = float(r['sep']) + (0.0 if dm < 2 else 10.0)
    if k not in best or score < best[k][0]:
        best[k] = (score, int(r['source_id']))
ids3 = sorted({v[1] for v in best.values()})
all3 = sorted({int(s) for s in cone['source_id']})
log('matched', len(best), 'of', len(up), '; DR3 ids in cones', len(all3))
idt = Table([all3], names=('source_id',), dtype=('i8',))

# 3. DR3 non-single-star tables
for tbl in ('nss_two_body_orbit', 'nss_acceleration_astro', 'nss_non_linear_spectro', 'nss_vim_fl'):
    save(gaia(f"select n.* from gaiadr3.{tbl} as n join tap_upload.ids as i on n.source_id = i.source_id",
              idt, 'ids'), f'dr3_{tbl}.csv')
# DR3 variability (eclipsing binary / planetary transit classification)
save(gaia("select v.* from gaiadr3.vari_classifier_result as v join tap_upload.ids as i "
          "on v.source_id = i.source_id", idt, 'ids'), 'dr3_vari_classifier_result.csv')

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
log('dr3_neighbourhood columns', nb, '->', c3, c4)
ids4 = []
if c3 and c4:
    nbt = gaia(f"select n.* from gaiadr4.dr3_neighbourhood as n join tap_upload.ids as i on n.{c3} = i.source_id",
               idt, 'ids')
    save(nbt, 'dr4_dr3_neighbourhood.csv')
    if nbt is not None:
        ids4 = sorted({int(x) for x in nbt[c4]})
if not ids4:  # fall back to a positional match of the best DR3 sources
    log('no neighbourhood ids; using a 1" cone around the DR3 best matches')
    bt = Table(rows=[(int(r['source_id']), float(r['ra']), float(r['dec'])) for r in cone
                     if int(r['source_id']) in set(ids3)], names=('dr3_id', 'ra', 'dec'))
    p = gaia("select t.dr3_id, g.source_id from tap_upload.b as t join gaiadr4.gaia_source as g "
             "on 1=CONTAINS(POINT(g.ra, g.dec), CIRCLE(t.ra, t.dec, 1.0/3600.0))", bt, 'b')
    save(p, 'dr4_posmatch.csv')
    if p is not None:
        ids4 = sorted({int(x) for x in p['source_id']})
log('DR4 ids', len(ids4))
id4 = Table([ids4], names=('source_id',), dtype=('i8',))
if ids4:
    save(gaia("select g.* from gaiadr4.gaia_source as g join tap_upload.ids as i on g.source_id = i.source_id",
              id4, 'ids'), 'dr4_gaia_source.csv')
    for tbl in dr4_tables[2:]:
        if tbl in ('all_source_astrometry',):
            continue  # epoch-level table: leads only, below
        cols4 = cn.get(tbl, [])
        if cols4 and 'source_id' not in cols4:
            log('skip', tbl, '(no source_id column):', cols4[:12])
            continue
        save(gaia(f"select n.* from gaiadr4.{tbl} as n join tap_upload.ids as i on n.source_id = i.source_id",
                  id4, 'ids'), f'dr4_{tbl}.csv')
log('done')
