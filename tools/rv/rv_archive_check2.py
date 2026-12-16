#!/usr/bin/env python3
"""Second pass: VizieR spectroscopic surveys (LAMOST, APOGEE, CKS...) and imaging catalogues by TAP,
Keck HIRES/KPF by name and wider radius, NEID. usage: rv_archive_check2.py OUTDIR (reads coords from
results of the first pass, falls back to the hard-coded list)."""
import csv, io, json, os, sys, urllib.parse, urllib.request

out = sys.argv[1]
os.makedirs(out, exist_ok=True)
coords = {'10284655': (0, 0)}
try:
    import glob
    coords = json.load(open(sorted(glob.glob('results/rv/*/coords.json'))[0]))
except Exception as e:
    print('coords', e)
coords['ctrl_kepler10'] = (285.67942, 50.24130)  # Kepler-10, many HIRES spectra: control
print(coords)
TAP = 'https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync'


def get(url, timeout=600):
    return urllib.request.urlopen(urllib.request.Request(url, headers={'User-Agent': 'kepler-rv-check/1.0'}),
                                  timeout=timeout).read().decode('utf-8', 'replace')


def adql(base, q):
    return get(base + '?' + urllib.parse.urlencode({'request': 'doQuery', 'lang': 'ADQL', 'format': 'csv', 'query': q}))


def save(name, text):
    open(os.path.join(out, name), 'w').write(text)


summary = []
# VizieR tables: find by catalogue prefix or by words in the description
pre = ['III/286', 'V/164', 'V/156', 'V/153', 'V/146', 'V/149', 'J/AJ/154/107', 'J/AJ/153/71', 'J/AJ/155/161',
       'J/ApJS/270/8', 'J/AJ/156/292', 'J/AJ/157/218', 'J/ApJS/245/34', 'J/AJ/159/280', 'III/284', 'III/283',
       'J/ApJS/256/14', 'V/154', 'V/158', 'V/161', 'V/165', 'J/A+A/628/A94']
words = ['LAMOST', 'APOGEE', 'California-Kepler', 'Robo-AO']
try:
    cond = ' or '.join([f"table_name like '{p}%'" for p in pre])
    t = adql(TAP, f'select table_name, description from TAP_SCHEMA.tables where {cond}')
    save('vizier_tables.csv', t)
    tabs = [r for r in csv.DictReader(io.StringIO(t))]
    tabs = tabs[:120]
    print(len(tabs), 'tables')
except Exception as e:
    print('schema error', e); tabs = []
for tb in tabs:
    name = tb['table_name']
    try:
        cols = adql(TAP, f"select column_name from TAP_SCHEMA.columns where table_name='{name}'")
        cl = [c.strip().strip('"') for c in cols.splitlines()[1:]]
    except Exception as e:
        print(name, 'cols', e); continue
    rac = next((c for c in ('RAJ2000', 'RA_ICRS', 'RAdeg', '_RA', 'RA', 'ra') if c in cl), None)
    dec = next((c for c in ('DEJ2000', 'DE_ICRS', 'DEdeg', '_DE', 'DE', 'Dec', 'dec') if c in cl), None)
    kicc = next((c for c in ('KIC', 'KICID', 'kepid', 'KepID') if c in cl), None)
    for k, (ra, de) in coords.items():
        try:
            if rac and dec:
                w = f"1=CONTAINS(POINT('ICRS',\"{rac}\",\"{dec}\"),CIRCLE('ICRS',{ra},{de},{3/3600}))"
            elif kicc:
                w = f'"{kicc}"={k}'
            else:
                continue
            r = adql(TAP, f'select * from "{name}" where {w}')
            n = max(0, len([l for l in r.splitlines() if l.strip()]) - 1)
            if n:
                save(f'viz_{k}_{name.replace("/", "_")}.csv', r)
                rvc = [c for c in cl if any(x in c.lower() for x in ('rv', 'vrad', 'vhel', 'hrv', 'vscat', 'nvis', 'nobs'))]
                summary.append({'kic': k, 'table': name, 'rows': n, 'desc': tb['description'][:120], 'rv_cols': ' '.join(rvc)})
                print(k, name, n, tb['description'][:80], rvc)
        except Exception as e:
            print(k, name, 'error', str(e)[:200])
# Keck: HIRES and KPF by wider radius and by name
for tbn in ('koa_hires', 'koa_kpf'):
    for k, (ra, de) in coords.items():
        try:
            r = adql('https://koa.ipac.caltech.edu/TAP/sync',
                     f"select koaid,date_obs,targname,progpi,progtitl,ra,dec from {tbn} where "
                     f"contains(point('icrs',ra,dec),circle('icrs',{ra},{de},{60/3600}))=1")
            n = max(0, len([l for l in r.splitlines() if l.strip()]) - 1)
            save(f'koa_{tbn}_{k}_60as.csv', r)
            summary.append({'kic': k, 'table': tbn + ' 60as', 'rows': n, 'desc': r[:150], 'rv_cols': ''})
            print(k, tbn, n, r[:300])
        except Exception as e:
            print(k, tbn, 'error', str(e)[:200])
    try:
        names = ' or '.join([f"targname like '%{k}%'" for k in coords] + ["targname like '%4815%'"])
        r = adql('https://koa.ipac.caltech.edu/TAP/sync', f"select koaid,date_obs,targname,progpi,ra,dec from {tbn} where {names}")
        save(f'koa_{tbn}_byname.csv', r); print(tbn, 'by name', r[:600])
    except Exception as e:
        print(tbn, 'byname error', str(e)[:200])
# NEID
try:
    from pyneid.neid import Neid
    for k, (ra, de) in coords.items():
        try:
            p = os.path.join(out, f'neid_{k}.csv')
            Neid.query_position(datalevel='l2', position=f'circle {ra} {de} 0.003', format='csv', outpath=p)
            n = max(0, len(open(p).read().splitlines()) - 1) if os.path.exists(p) else 0
            summary.append({'kic': k, 'table': 'neid', 'rows': n, 'desc': '', 'rv_cols': ''}); print(k, 'neid', n)
        except Exception as e:
            print(k, 'neid error', str(e)[:200])
except Exception as e:
    print('pyneid', e)
with open(os.path.join(out, 'summary2.csv'), 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=['kic', 'table', 'rows', 'desc', 'rv_cols']); w.writeheader(); w.writerows(summary)
print('done')
