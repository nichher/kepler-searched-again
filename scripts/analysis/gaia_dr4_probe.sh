#!/bin/bash
# Is Gaia DR4 in the Gaia archive's TAP service? List its tables, then cone-search Kepler-512 (KIC 11259686).
set -u
python3 - "$OUT" <<'PY'
import sys, urllib.request, urllib.parse
out = sys.argv[1]
def q(adql):
    url = 'https://gea.esac.esa.int/tap-server/tap/sync?' + urllib.parse.urlencode({'REQUEST': 'doQuery', 'LANG': 'ADQL', 'FORMAT': 'csv', 'QUERY': adql})
    try: return urllib.request.urlopen(url, timeout=180).read().decode()
    except Exception as e: return f'error: {e}\n'
t = q("select schema_name, table_name from tap_schema.tables where schema_name like 'gaiadr4%' order by table_name")
open(f'{out}/dr4_tables.csv', 'w').write(t); print(t[:6000])
ra, dec = 298.26895, 48.91674
c = q(f"select top 20 *, DISTANCE(POINT({ra},{dec}), POINT(ra,dec))*3600 as sep from gaiadr4.gaia_source where 1=CONTAINS(POINT(ra,dec), CIRCLE({ra},{dec},{10/3600})) order by sep")
open(f'{out}/dr4_cone_11259686.csv', 'w').write(c); print(c[:6000])
PY
