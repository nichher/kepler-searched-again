#!/bin/bash
# Kepler eclipsing-binary catalogue (Kirk et al. 2016, VizieR J/AJ/151/68) in full, plus DR25 stellar
# parameters and Berger et al. 2020 Gaia-based radii for the stars in $KICS (default: the s20k vet v2 passes).
set -u
KICS=${KICS:-candidates/s20k_v2_pass_kics.txt}
python3 - "$OUT" "$KICS" <<'PY'
import sys, urllib.request, urllib.parse
out, kf = sys.argv[1], sys.argv[2]
kics = [l.strip() for l in open(kf) if l.strip()]
def get(url, name):
    try:
        r = urllib.request.urlopen(url, timeout=300).read().decode('utf-8', 'replace')
    except Exception as e:
        r = f'error: {e}\n'
    open(f'{out}/{name}', 'w').write(r)
    print('==', name, len(r.splitlines()), 'lines'); print(r[:1500])
tap = 'https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync?'
def adql(q, name):
    get(tap + urllib.parse.urlencode({'request': 'doQuery', 'lang': 'ADQL', 'format': 'csv', 'query': q}), name)
# table names first, since VizieR's asu-tsv path answered 404
adql("select table_name from TAP_SCHEMA.tables where table_name like 'J/AJ/151/68%' or table_name like 'J/AJ/159/280%'",
     'vizier_tables.csv')
names = [l.strip().strip('"') for l in open(f'{out}/vizier_tables.csv').read().splitlines()[1:] if l.strip()]
for t in names:
    safe = t.replace('/', '_')
    if t.startswith('J/AJ/151/68'):
        adql(f'select * from "{t}"', f'kirk2016_{safe}.csv')
    else:
        adql(f'select * from "{t}" where KIC in ({",".join(kics)})', f'berger2020_{safe}.csv')
# Villanova Kepler EB catalogue as a second source
get('https://keplerebs.villanova.edu/results/?' + urllib.parse.urlencode({'q': '{"sort":"kic","incat1":true}', 'format': 'csv'}),
    'villanova_ebs.csv')
q = ("select kepid,teff,logg,radius,mass,dens,kepmag,feh from keplerstellar where st_delivname='q1_q17_dr25_stellar' "
     f"and kepid in ({','.join(kics)})")
get('https://exoplanetarchive.ipac.caltech.edu/TAP/sync?' + urllib.parse.urlencode({'query': q, 'format': 'csv'}), 'dr25_stellar_pass.csv')
PY
