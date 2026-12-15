#!/bin/bash
# Gaia DR3 neighbours within 20" and null epochs for three v2.2 second-signal candidates.
set -u
python3 -m pip install --quiet pandas 2>&1 | tail -1
python3 - "$OUT" <<'PY'
import sys, urllib.parse, urllib.request
out = sys.argv[1]
def get(url):
    try: return urllib.request.urlopen(url, timeout=120).read().decode()
    except Exception as e: return f'error: {e}\n'
for k in (7287677, 7047824, 5631257):
    a = get('https://exoplanetarchive.ipac.caltech.edu/TAP/sync?' + urllib.parse.urlencode(
        {'query': f'select ra, dec from q1_q17_dr25_stellar where kepid={k}', 'format': 'csv'}))
    print(k, a.strip().replace('\n', ' | '))
    try: ra, dec = map(float, a.strip().splitlines()[1].split(','))
    except Exception: continue
    adql = (f"select source_id, ra, dec, phot_g_mean_mag, ruwe, ipd_frac_multi_peak, non_single_star, "
            f"DISTANCE(POINT({ra},{dec}), POINT(ra,dec))*3600 as sep from gaiadr3.gaia_source "
            f"where 1=CONTAINS(POINT(ra,dec), CIRCLE({ra},{dec},{20/3600})) order by sep")
    t = get('https://gea.esac.esa.int/tap-server/tap/sync?' + urllib.parse.urlencode(
        {'REQUEST': 'doQuery', 'LANG': 'ADQL', 'FORMAT': 'csv', 'QUERY': adql}))
    open(f'{out}/gaia_{k}.csv', 'w').write(t); print(t[:2000])
PY
while read k P E D; do
  python3 scripts/analysis/vet_null.py $k $P $E $D 2>&1 | tee "$OUT/${k}_null.txt" | tail -60
done <<'L'
7287677 24.24789803 54982.027882 4.5
7047824 8.46619268 54967.760508 1.5
5631257 5.02693458 54965.548689 2.5
L
