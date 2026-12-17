#!/usr/bin/env python3
"""Look for public spectra / radial velocities of a few Kepler stars.

usage: rv_archive_check.py targets.csv OUTDIR
Every source is wrapped on its own; a failure is written to the log and the next source runs.
Writes OUTDIR/<source>.txt (raw answers) and OUTDIR/summary.csv (one row per star and source).
"""
import csv, io, json, os, sys, traceback, urllib.parse, urllib.request

targets, out = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)
stars = list(csv.DictReader(open(targets)))
kics = [s['kic'] for s in stars]
summary = []


def save(name, text):
    with open(os.path.join(out, name), 'a') as f:
        f.write(text if text.endswith('\n') else text + '\n')


def get(url, timeout=120, data=None):
    req = urllib.request.Request(url, data=data, headers={'User-Agent': 'kepler-rv-check/1.0'})
    return urllib.request.urlopen(req, timeout=timeout).read().decode('utf-8', 'replace')


def note(kic, source, found, detail):
    summary.append({'kic': kic, 'source': source, 'found': found, 'detail': str(detail)[:400]})
    print(f'[{kic}] {source}: {found} {str(detail)[:300]}', flush=True)


def section(name):
    print(f'\n===== {name}', flush=True)


def tap_csv(base, query, timeout=180):
    url = base + '?' + urllib.parse.urlencode({'request': 'doQuery', 'lang': 'ADQL', 'format': 'csv', 'query': query})
    return get(url, timeout)


# 1. DR25 stellar parameters + coordinates, and KOIs on these stars (NASA Exoplanet Archive)
coords = {}
section('exoplanet archive')
try:
    q = ("select kepid,ra,dec,kepmag,teff,logg,radius,mass,dens from keplerstellar "
         f"where st_delivname='q1_q17_dr25_stellar' and kepid in ({','.join(kics)})")
    t = get('https://exoplanetarchive.ipac.caltech.edu/TAP/sync?' + urllib.parse.urlencode({'query': q, 'format': 'csv'}))
    save('dr25_stellar.csv', t)
    for r in csv.DictReader(io.StringIO(t)):
        coords[r['kepid']] = (float(r['ra']), float(r['dec']))
        note(r['kepid'], 'dr25_stellar', 'yes', f"Kp {r['kepmag']} Teff {r['teff']} R {r['radius']} M {r['mass']}")
    q = ("select kepid,kepoi_name,koi_disposition,koi_period,koi_prad,koi_depth from cumulative "
         f"where kepid in ({','.join(kics)})")
    t = get('https://exoplanetarchive.ipac.caltech.edu/TAP/sync?' + urllib.parse.urlencode({'query': q, 'format': 'csv'}))
    save('koi_cumulative.csv', t)
    print(t)
except Exception as e:
    print('exoplanet archive error', e)
if len(coords) < len(kics):  # fall back to the KIC on VizieR
    try:
        q = f'select KIC,RAJ2000,DEJ2000,kepmag from "V/133/kic" where KIC in ({",".join(kics)})'
        t = tap_csv('https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync', q)
        save('kic_vizier.csv', t)
        for r in csv.DictReader(io.StringIO(t)):
            coords.setdefault(r['KIC'], (float(r['RAJ2000']), float(r['DEJ2000'])))
    except Exception as e:
        print('KIC vizier error', e)
print('coords', coords)
json.dump(coords, open(os.path.join(out, 'coords.json'), 'w'))

# 2. Gaia DR3: mean RV, RV scatter indicators (only for G_RVS <~ 14), RUWE, non-single-star solutions
section('gaia dr3')
for k, (ra, de) in coords.items():
    try:
        q = ("select source_id,phot_g_mean_mag,grvs_mag,radial_velocity,radial_velocity_error,rv_nb_transits,"
             "rv_amplitude_robust,rv_chisq_pvalue,rv_renormalised_gof,rv_method_used,ruwe,non_single_star,"
             "DISTANCE(POINT('ICRS',ra,dec),POINT('ICRS',%f,%f))*3600 as sep from gaiadr3.gaia_source "
             "where 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',%f,%f,%f)) order by sep" % (ra, de, ra, de, 5 / 3600))
        t = tap_csv('https://gea.esac.esa.int/tap-server/tap/sync', q)
        save(f'gaia_{k}.csv', t)
        rows = list(csv.DictReader(io.StringIO(t)))
        if rows:
            r = rows[0]
            note(k, 'gaia_dr3', 'yes' if r['radial_velocity'] else 'no RV',
                 {x: r[x] for x in ('sep', 'phot_g_mean_mag', 'grvs_mag', 'radial_velocity', 'radial_velocity_error',
                                    'rv_nb_transits', 'rv_amplitude_robust', 'rv_chisq_pvalue', 'ruwe', 'non_single_star')})
        else:
            note(k, 'gaia_dr3', 'no source', '')
    except Exception as e:
        note(k, 'gaia_dr3', 'error', e)

# 3. VizieR sweep: every catalogue with a row within 3 arcsec; flag those that carry an RV column
section('vizier sweep')
try:
    from astroquery.vizier import Vizier
    import astropy.units as u
    from astropy.coordinates import SkyCoord
    rvcols = ('rv', 'hrv', 'vrad', 'vhelio', 'vr', 'rvel', 'radvel', 'vhel', 'vscatter', 'rvmean', 'rv_mean', 'vrad_avg')
    v = Vizier(columns=['*', '_r'], row_limit=20, timeout=300)
    for k, (ra, de) in coords.items():
        try:
            res = v.query_region(SkyCoord(ra * u.deg, de * u.deg), radius=3 * u.arcsec)
            lines, hits = [], []
            for name in res.keys():
                tb = res[name]
                cols = [c for c in tb.colnames if c.lower().replace('_', '') in {x.replace('_', '') for x in rvcols}
                        or c.lower().startswith(('hrv', 'vrad', 'vhelio', 'rv'))]
                lines.append(f'--- {name} ({len(tb)} rows) {tb.meta.get("description", "")}')
                if cols:
                    hits.append(name)
                    lines.append('\n'.join(tb[[c for c in tb.colnames if c in cols or c in ('_r', 'Name', 'obsid', 'Nvis', 'NVISITS', 'Nobs', 'nVisits', 'Date', 'MJD', 'JD', 'snrg', 'SNR')]].pformat(max_width=-1, max_lines=-1)))
            save(f'vizier_{k}.txt', '\n'.join(lines))
            note(k, 'vizier_rv_catalogues', len(hits), ';'.join(hits))
        except Exception as e:
            note(k, 'vizier_sweep', 'error', e)
except Exception as e:
    print('vizier import error', e)

# 4. ESO archive (HARPS, ESPRESSO, UVES, FEROS...): ObsCore cone search
section('eso')
for k, (ra, de) in coords.items():
    try:
        q = ("select instrument_name,dp_id,obs_release_date,t_min,em_min,em_max,dataproduct_type from ivoa.ObsCore "
             "where 1=CONTAINS(POINT('ICRS',s_ra,s_dec),CIRCLE('ICRS',%f,%f,%f))" % (ra, de, 10 / 3600))
        t = tap_csv('https://archive.eso.org/tap_obs/sync', q)
        save(f'eso_{k}.csv', t)
        rows = list(csv.DictReader(io.StringIO(t)))
        note(k, 'eso_obscore', len(rows), sorted({r['instrument_name'] for r in rows}))
    except Exception as e:
        note(k, 'eso_obscore', 'error', e)

# 5. Keck Observatory Archive (HIRES, KPF, NIRSPEC...)
section('koa')
try:
    tabs = tap_csv('https://koa.ipac.caltech.edu/TAP/sync', "select table_name from TAP_SCHEMA.tables")
    save('koa_tables.csv', tabs)
    koatabs = [l.strip().strip('"') for l in tabs.splitlines()[1:] if l.strip().strip('"').startswith('koa_')]
    print('koa tables', koatabs)
except Exception as e:
    koatabs = ['koa_hires', 'koa_kpf']
    print('koa tables error', e)
for k, (ra, de) in coords.items():
    found = {}
    for tb in koatabs:
        if not any(x in tb for x in ('hires', 'kpf', 'nirspec', 'hispec', 'esi', 'lris', 'deimos', 'mosfire', 'osiris', 'nirc2')):
            continue
        try:
            q = ("select * from %s where contains(point('icrs',ra,dec),circle('icrs',%f,%f,%f))=1"
                 % (tb, ra, de, 10 / 3600))
            t = tap_csv('https://koa.ipac.caltech.edu/TAP/sync', q)
            n = max(0, len([l for l in t.splitlines() if l.strip()]) - 1)
            if n and not t.lower().startswith('<'):
                found[tb] = n
                save(f'koa_{k}_{tb}.csv', t)
        except Exception as e:
            found[tb] = f'error {e}'
    note(k, 'koa', sum(v for v in found.values() if isinstance(v, int)), found)

# 6. DACE (HARPS, HARPS-N, SOPHIE, CORALIE, ESPRESSO public RVs)
section('dace')
try:
    from dace_query.spectroscopy import Spectroscopy
    from astropy.coordinates import SkyCoord, Angle
    import astropy.units as u
    for k, (ra, de) in coords.items():
        try:
            r = Spectroscopy.query_region(sky_coord=SkyCoord(ra * u.deg, de * u.deg), angle=Angle('0d0m10s'), output_format='dict')
            n = len(next(iter(r.values()))) if r else 0
            save(f'dace_{k}.json', json.dumps({a: list(map(str, b))[:200] for a, b in r.items()}))
            note(k, 'dace', n, {a: sorted(set(map(str, b)))[:10] for a, b in r.items() if a in ('ins_name', 'obj_id_catname', 'instrument')})
        except Exception as e:
            note(k, 'dace', 'error', repr(e)[:300])
except Exception as e:
    print('dace import error', e)

# 7. SOPHIE archive (OHP)
section('sophie')
for k, (ra, de) in coords.items():
    try:
        o = urllib.parse.quote(f'{ra:.5f} {de:+.5f}')
        t = get(f'http://atlas.obs-hp.fr/sophie/sophie.cgi?n=sophiecc&c=o&o={o}&r=0.2&a=csv&ob=ra,seq', 120)
        save(f'sophie_{k}.txt', t)
        n = len([l for l in t.splitlines() if l.strip() and not l.startswith('#')])
        note(k, 'sophie', n, t[:200].replace('\n', ' | '))
    except Exception as e:
        note(k, 'sophie', 'error', e)

# 8. TIC id + ExoFOP-TESS spectroscopy listing; ExoFOP-Kepler for KOIs
section('exofop')
try:
    from astroquery.mast import Catalogs
    import astropy.units as u
    from astropy.coordinates import SkyCoord
    for k, (ra, de) in coords.items():
        try:
            tic = Catalogs.query_region(SkyCoord(ra * u.deg, de * u.deg), radius=3 * u.arcsec, catalog='TIC')
            tic.sort('dstArcSec')
            tid = str(tic[0]['ID'])
            t = get(f'https://exofop.ipac.caltech.edu/tess/target.php?id={tid}&json', 120)
            save(f'exofop_tess_{k}.json', t)
            j = json.loads(t)
            spec = j.get('spectroscopy', [])
            note(k, 'exofop_tess', len(spec), f'TIC {tid}; ' + json.dumps(spec)[:300])
        except Exception as e:
            note(k, 'exofop_tess', 'error', e)
except Exception as e:
    print('mast import error', e)
for k in kics:
    try:
        t = get(f'https://exofop.ipac.caltech.edu/kepler/edit_target.php?id={k}', 120)
        save(f'exofop_kepler_{k}.html', t)
        low = t.lower()
        i = low.find('spectroscopy')
        note(k, 'exofop_kepler', 'page', 'spectroscopy section found' if i >= 0 else 'no spectroscopy word')
    except Exception as e:
        note(k, 'exofop_kepler', 'error', e)

# 9. NEID archive (WIYN), via pyneid if present
section('neid')
try:
    from pyneid.neid import Neid
    for k, (ra, de) in coords.items():
        try:
            p = os.path.join(out, f'neid_{k}.csv')
            Neid.query_position(f'circle {ra} {de} 0.003', datalevel='l2', format='csv', outpath=p)
            n = max(0, len(open(p).read().splitlines()) - 1) if os.path.exists(p) else 0
            note(k, 'neid', n, '')
        except Exception as e:
            note(k, 'neid', 'error', e)
except Exception as e:
    print('pyneid not available', e)

with open(os.path.join(out, 'summary.csv'), 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=['kic', 'source', 'found', 'detail'])
    w.writeheader(); w.writerows(summary)
print('done', len(summary), 'rows')
