#!/usr/bin/env python3
"""HARPS pilot, part A: which of our leads have public high-resolution spectra / RVs?

usage: harps_archive.py tools/harps/targets.csv OUTDIR

Looks every target up in: ESO archive (HARPS, ESPRESSO, FEROS, UVES; reduced ObsCore products and raw frames),
DACE public RVs (HARPS, HARPS-N, SOPHIE, CORALIE, ESPRESSO), the TNG archive (HARPS-N) at IA2, Keck KOA (HIRES, KPF)
and the SOPHIE archive. Three control stars (Kepler-78, K2-18, tau Ceti) show whether an empty answer is real.
Where DACE has RVs, fits a circular orbit at the lead's period and gives the 3-sigma limit on the RV semi-amplitude
next to the semi-amplitude a planet of the transit's size would give.
Every source is wrapped on its own; a failure goes to the log and the next source runs.
Writes OUTDIR/summary.csv (one row per star and source), OUTDIR/limits.csv and the raw answers.
"""
import csv, io, json, math, os, sys, urllib.parse, urllib.request

targets, out = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)
stars = list(csv.DictReader(open(targets)))
summary = []
R = 10 / 3600  # 10 arcsec cone


def save(name, text):
    with open(os.path.join(out, name), 'a') as f:
        f.write(text if text.endswith('\n') else text + '\n')


def get(url, timeout=120, data=None):
    req = urllib.request.Request(url, data=data, headers={'User-Agent': 'kepler-harps-pilot/1.0'})
    return urllib.request.urlopen(req, timeout=timeout).read().decode('utf-8', 'replace')


def tap_csv(base, query, timeout=180, fmt='csv'):
    # synchronous TAP lives at BASE/sync; IA2 was called without it and answered with its HTML home page
    if not base.rstrip('/').endswith('/sync'):
        base = base.rstrip('/') + '/sync'
    url = base + '?' + urllib.parse.urlencode({'REQUEST': 'doQuery', 'LANG': 'ADQL', 'FORMAT': fmt, 'QUERY': query})
    try:
        return get(url, timeout)
    except urllib.error.HTTPError as e:  # keep the service's error text: ESO answered a bare 'HTTP Error 400'
        raise RuntimeError(f'HTTP {e.code}: {e.read()[:300].decode("utf-8", "replace")}') from None


def note(sid, source, found, detail=''):
    summary.append({'id': sid, 'source': source, 'found': found, 'detail': str(detail)[:500]})
    print(f'[{sid}] {source}: {found} {str(detail)[:300]}', flush=True)


def section(name):
    print(f'\n===== {name}', flush=True)


def nrows(t):
    if t.lstrip().startswith('<'):
        raise RuntimeError('non-CSV answer: ' + t[:200].replace('\n', ' '))
    return list(csv.DictReader(io.StringIO(t)))


# 0. coordinates: KIC from the exoplanet archive DR25 stellar table (MAST as fallback); EPIC/name rows carry them
coords = {}
for s in stars:
    if s['ra'] and s['dec']:
        coords[s['id']] = (float(s['ra']), float(s['dec']))
kics = [s['id'] for s in stars if s['kind'] == 'kic' and s['id'] not in coords]
section('coordinates')
if kics:
    try:
        q = ("select kepid,ra,dec,kepmag from keplerstellar where st_delivname='q1_q17_dr25_stellar' "
             f"and kepid in ({','.join(kics)})")
        t = get('https://exoplanetarchive.ipac.caltech.edu/TAP/sync?' + urllib.parse.urlencode({'query': q, 'format': 'csv'}))
        save('kic_coords.csv', t)
        for r in csv.DictReader(io.StringIO(t)):
            coords[r['kepid']] = (float(r['ra']), float(r['dec']))
    except Exception as e:
        print('exoplanet archive error', e)
try:
    from astroquery.mast import Catalogs
    for k in kics:
        if k in coords:
            continue
        try:
            t = Catalogs.query_criteria(catalog='TIC', KIC=k)
            coords[k] = (float(t[0]['ra']), float(t[0]['dec']))
        except Exception as e:
            print('MAST KIC lookup error', k, e)
except Exception as e:
    print('astroquery.mast import error', e)
print('coords for', len(coords), 'of', len(stars))
json.dump(coords, open(os.path.join(out, 'coords.json'), 'w'))

# 1. TIC parameters (for the expected RV amplitude) and V-ish brightness
tic = {}
section('tic')
try:
    from astroquery.mast import Catalogs
    import astropy.units as u
    from astropy.coordinates import SkyCoord
    for sid, (ra, de) in coords.items():
        try:
            t = Catalogs.query_region(SkyCoord(ra * u.deg, de * u.deg), radius=4 * u.arcsec, catalog='TIC')
            t.sort('dstArcSec')
            r = t[0]
            d = {c: str(r[c]).replace('--', '') for c in ('ID', 'Tmag', 'Vmag', 'Teff', 'rad', 'mass', 'dstArcSec')}
            tic[sid] = d
            note(sid, 'tic', 'yes', d)
        except Exception as e:
            note(sid, 'tic', 'error', e)
except Exception as e:
    print('tic import error', e)
json.dump(tic, open(os.path.join(out, 'tic.json'), 'w'))

# 2. ESO archive: reduced products (ivoa.ObsCore) and raw frames (dbo.raw)
section('eso')
ESO = 'https://archive.eso.org/tap_obs/sync'
SPEC = ('HARPS', 'ESPRESSO', 'FEROS', 'UVES', 'XSHOOTER', 'NIRPS', 'CRIRES', 'FLAMES')
for sid, (ra, de) in coords.items():
    try:
        q = ("select instrument_name,dp_id,obs_release_date,t_min,dataproduct_type,snr from ivoa.ObsCore "
             "where 1=CONTAINS(POINT('ICRS',s_ra,s_dec),CIRCLE('ICRS',%f,%f,%f))" % (ra, de, R))
        t = tap_csv(ESO, q)
        rows = nrows(t)
        if rows:
            save(f'eso_obscore_{sid}.csv', t)
        ins = {}
        for r in rows:
            ins[r['instrument_name']] = ins.get(r['instrument_name'], 0) + 1
        note(sid, 'eso_reduced', sum(v for k, v in ins.items() if k.upper().startswith(SPEC)), ins)
    except Exception as e:
        note(sid, 'eso_reduced', 'error', e)
    try:
        q = ("select instrument,dp_id,date_obs,object,dp_cat,dp_type,exposure,release_date from dbo.raw "
             "where ra between %f and %f and dec between %f and %f and dp_cat='SCIENCE'"
             % (ra - R / max(0.05, math.cos(math.radians(de))), ra + R / max(0.05, math.cos(math.radians(de))), de - R, de + R))
        t = tap_csv(ESO, q)
        rows = nrows(t)
        if rows:
            save(f'eso_raw_{sid}.csv', t)
        ins = {}
        for r in rows:
            ins[r['instrument']] = ins.get(r['instrument'], 0) + 1
        note(sid, 'eso_raw', sum(v for k, v in ins.items() if k.upper().startswith(SPEC)), ins)
    except Exception as e:
        note(sid, 'eso_raw', 'error', e)

# 2b. Gaia DR3: RUWE, RV and RV scatter (a binary companion shows up here first)
section('gaia')
for sid, (ra, de) in coords.items():
    try:
        q = ("select source_id,phot_g_mean_mag,ruwe,radial_velocity,radial_velocity_error,rv_nb_transits,"
             "rv_amplitude_robust,rv_chisq_pvalue,non_single_star,"
             "DISTANCE(POINT('ICRS',ra,dec),POINT('ICRS',%f,%f))*3600 as sep from gaiadr3.gaia_source "
             "where 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',%f,%f,%f)) order by sep" % (ra, de, ra, de, 3 / 3600))
        rows = nrows(tap_csv('https://gea.esac.esa.int/tap-server/tap/sync', q))
        note(sid, 'gaia_dr3', 'yes' if rows else 'no source', rows[0] if rows else '')
    except Exception as e:
        note(sid, 'gaia_dr3', 'error', e)

# 3. DACE public spectroscopy (region search; RV time series for every object found)
section('dace')
dace_ts = {}
try:
    from dace_query.spectroscopy import Spectroscopy
    from astropy.coordinates import SkyCoord, Angle
    import astropy.units as u
    for sid, (ra, de) in coords.items():
        try:
            r = Spectroscopy.query_region(sky_coord=SkyCoord(ra * u.deg, de * u.deg), angle=Angle('0d0m10s'),
                                          output_format='dict')
            n = len(next(iter(r.values()))) if r else 0
            if n:
                save(f'dace_region_{sid}.json', json.dumps({a: list(map(str, b))[:500] for a, b in r.items()}))
            names = []
            for key in ('obj_id_catname', 'target_catname', 'target_name'):
                for x in (r.get(key, []) if r else []):
                    if str(x) and str(x) not in names and str(x) != 'nan':
                        names.append(str(x))
            ins = sorted({str(x) for x in r.get('ins_name', [])}) if r else []
            note(sid, 'dace_region', n, {'objects': names[:5], 'instruments': ins})
            for nm in names[:3]:
                try:
                    ts = Spectroscopy.get_timeseries(target=nm, sorted_by_instrument=False, output_format='dict')
                    m = len(ts.get('rjd', []))
                    keep = {c: list(map(float, ts[c])) for c in ('rjd', 'rv', 'rv_err') if c in ts}
                    keep['ins_name'] = list(map(str, ts.get('ins_name', [])))
                    keep['drs_qc'] = list(map(str, ts.get('drs_qc', [])))
                    save(f'dace_ts_{sid}_{nm.replace(" ", "_")}.json', json.dumps(keep))
                    dace_ts.setdefault(sid, []).append((nm, keep))
                    note(sid, 'dace_timeseries', m, nm)
                except Exception as e:
                    note(sid, 'dace_timeseries', 'error', f'{nm}: {e!r}'[:300])
        except Exception as e:
            note(sid, 'dace_region', 'error', repr(e)[:300])
except Exception as e:
    print('dace import error', e)

# 4. TNG archive at IA2 (HARPS-N): find the table first, then cone search
section('tng / harps-n')
IA2 = ['https://archives.ia2.inaf.it/vo/tap/projects', 'http://archives.ia2.inaf.it/vo/tap/projects']
tng_base = tng_tab = None
for base in IA2:
    try:
        t = tap_csv(base, "select table_name from TAP_SCHEMA.tables", 120)
        save('ia2_tables.csv', t)
        if t.lstrip().startswith('<'):
            raise RuntimeError('TAP returned HTML, not a table list')
        tabs = [r.get('table_name', '') for r in csv.DictReader(io.StringIO(t))]
        cand = [x for x in tabs if any(k in x.lower() for k in ('tng', 'harps'))]
        print('IA2 tng tables', cand)
        for x in cand:
            c = tap_csv(base, f"select column_name from TAP_SCHEMA.columns where table_name='{x}'", 120)
            cols = [l.strip().strip('"').lower() for l in c.splitlines()[1:]]
            save('ia2_columns.txt', f'{x}: {cols}')
            if ('s_ra' in cols or 'ra' in cols) and tng_tab is None:
                tng_base, tng_tab = base, (x, 's_ra' if 's_ra' in cols else 'ra', 's_dec' if 's_dec' in cols else 'dec')
        break
    except Exception as e:
        print('IA2 TAP error', base, e)
print('TNG table', tng_tab)
for sid, (ra, de) in coords.items():
    if not tng_tab:
        note(sid, 'tng_harpsn', 'error', 'no IA2 TNG table found')
        continue
    x, rc, dc = tng_tab
    try:
        q = (f"select * from {x} where 1=CONTAINS(POINT('ICRS',{rc},{dc}),CIRCLE('ICRS',{ra},{de},{R}))")
        t = tap_csv(tng_base, q, 180)
        rows = nrows(t)
        if rows:
            save(f'tng_{sid}.csv', t)
        ins = {}
        for r in rows:
            key = r.get('instrument_name') or r.get('instrument') or r.get('instrume') or '?'
            ins[key] = ins.get(key, 0) + 1
        note(sid, 'tng_harpsn', len(rows), ins)
    except Exception as e:
        note(sid, 'tng_harpsn', 'error', e)

# 5. Keck KOA (HIRES, KPF)
section('koa')
for sid, (ra, de) in coords.items():
    found = {}
    for tb in ('koa_hires', 'koa_kpf'):
        try:
            q = "select koaid from %s where contains(point('icrs',ra,dec),circle('icrs',%f,%f,%f))=1" % (tb, ra, de, R)
            found[tb] = len(nrows(tap_csv('https://koa.ipac.caltech.edu/TAP/sync', q)))
        except Exception as e:
            found[tb] = f'error {e}'[:120]
    note(sid, 'koa', sum(v for v in found.values() if isinstance(v, int)), found)

# 6. SOPHIE archive (OHP)
section('sophie')
for sid, (ra, de) in coords.items():
    try:
        o = urllib.parse.quote(f'{ra:.5f} {de:+.5f}')
        # https, short timeout: the archive answers 403 to automated clients (Dec 2026) rather than timing out;
        # SOPHIE RVs also come through DACE (section 3)
        t = get(f'https://atlas.obs-hp.fr/sophie/sophie.cgi?n=sophiecc&c=o&o={o}&r=0.17&a=csv&ob=ra,seq', 30)
        n = 0 if t.lstrip().startswith('<') else len([l for l in t.splitlines() if l.strip() and not l.startswith('#')])
        if n:
            save(f'sophie_{sid}.txt', t)
        note(sid, 'sophie', n, t[:160].replace('\n', ' | '))
    except Exception as e:
        note(sid, 'sophie', 'error', e)

# 7. RV limits where DACE gave points: circular orbit at the lead's period, free phase, per-instrument offsets
section('rv limits')
limits = []
try:
    import numpy as np

    def k_expected(depth_ppm, rstar, mstar, P):
        if not (depth_ppm and rstar and mstar and P):
            return float('nan'), float('nan')
        rp = math.sqrt(depth_ppm * 1e-6) * rstar * 109.1  # Earth radii
        # crude Chen & Kipping 2017 mass-radius: rocky below 1.23 Re, Neptune-like up to ~11 Re, 1 MJ above
        mp = rp ** 3.58 if rp < 1.23 else ((rp / 0.80) ** 1.7 if rp < 11 else 318.0)
        mp = min(mp, 318.0)
        k = 0.0895 * mp * (P / 365.25) ** (-1 / 3) * mstar ** (-2 / 3)  # m/s, circular, sin i = 1
        return rp, k

    def fit_k(t, y, e, ins, P):
        lab = sorted(set(ins))
        cols = [np.sin(2 * np.pi * t / P), np.cos(2 * np.pi * t / P)] + [np.array([1.0 if i == l else 0.0 for i in ins]) for l in lab]
        A = np.vstack(cols).T
        jit = 0.0
        for _ in range(20):  # add jitter until reduced chi2 ~ 1
            w = 1 / np.sqrt(e ** 2 + jit ** 2)
            c, *_ = np.linalg.lstsq(A * w[:, None], y * w, rcond=None)
            r = y - A @ c
            chi = np.sum((r * w) ** 2) / max(1, len(y) - A.shape[1])
            if chi <= 1.05:
                break
            jit = max(jit * 1.5, 0.5) if jit else max(1.0, np.std(r) * 0.5)
        w = 1 / np.sqrt(e ** 2 + jit ** 2)
        cov = np.linalg.pinv((A * w[:, None]).T @ (A * w[:, None]))
        k = math.hypot(c[0], c[1])
        sk = math.sqrt(max(cov[0, 0], cov[1, 1]))
        return k, sk, jit, len(y)

    for s in stars:
        sid = s['id']
        if sid not in dace_ts or not s['period_d']:
            continue
        P = float(s['period_d'])
        tp = tic.get(sid, {})
        f = lambda x: float(x) if x not in ('', 'None', 'nan', '--') else None
        rp, kexp = k_expected(f(s['depth_ppm'] or ''), f(tp.get('rad', '')), f(tp.get('mass', '')), P)
        for nm, ts in dace_ts[sid]:
            t = np.array(ts['rjd']); y = np.array(ts['rv']); e = np.array(ts['rv_err'])
            ins = ts['ins_name']
            ok = np.isfinite(t) & np.isfinite(y) & np.isfinite(e) & (e > 0)
            if 'drs_qc' in ts and len(ts['drs_qc']) == len(t):
                ok &= np.array([q.lower() not in ('false', '0') for q in ts['drs_qc']])
            if ok.sum() < 6:
                note(sid, 'rv_limit', 'too few points', f'{nm}: {int(ok.sum())}')
                continue
            k, sk, jit, n = fit_k(t[ok], y[ok], e[ok], [ins[i] for i in np.where(ok)[0]], P)
            k3 = k + 3 * sk
            span = float(t[ok].max() - t[ok].min())
            row = dict(id=sid, object=nm, n=n, span_d=round(span, 1), rv_rms_ms=round(float(np.std(y[ok])), 1),
                       rv_med_err_ms=round(float(np.median(e[ok])), 2), instruments=';'.join(sorted(set(ins))), period_d=P, k_fit_ms=round(k, 2),
                       k_err_ms=round(sk, 2), k_3sigma_ms=round(k3, 2), jitter_ms=round(jit, 2),
                       rp_earth=round(rp, 2) if rp == rp else '', k_expected_ms=round(kexp, 2) if kexp == kexp else '')
            limits.append(row)
            note(sid, 'rv_limit', f'K<{k3:.1f} m/s (3 sigma)', row)
except Exception as e:
    print('rv limit error', repr(e))
if limits:
    with open(os.path.join(out, 'limits.csv'), 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(limits[0]))
        w.writeheader(); w.writerows(limits)

with open(os.path.join(out, 'summary.csv'), 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=['id', 'source', 'found', 'detail'])
    w.writeheader(); w.writerows(summary)

# compact table: one line per star
section('table')
lab = {s['id']: s for s in stars}
srcs = ['eso_reduced', 'eso_raw', 'dace_region', 'tng_harpsn', 'koa', 'sophie']
lines = ['id\tnote\t' + '\t'.join(srcs) + '\tlabel']
for s in stars:
    got = {x['source']: x['found'] for x in summary if x['id'] == s['id']}
    lines.append(f"{s['id']}\t{s['note']}\t" + '\t'.join(str(got.get(x, '-')) for x in srcs) + f"\t{s['label']}")
save('table.tsv', '\n'.join(lines))
print('\n'.join(lines))
print('done', len(summary), 'rows')
