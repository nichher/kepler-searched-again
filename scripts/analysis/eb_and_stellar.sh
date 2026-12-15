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
viz = 'https://vizier.cds.unistra.fr/viz-bin/asu-tsv?'
get(viz + urllib.parse.urlencode({'-source': 'J/AJ/151/68', '-out.all': '', '-out.max': 'unlimited'}), 'kepler_eb_kirk2016.tsv')
get(viz + urllib.parse.urlencode({'-source': 'J/AJ/159/280', '-out.all': '', '-out.max': 'unlimited', 'KIC': ','.join(kics)}), 'berger2020_pass.tsv')
q = ("select kepid,teff,logg,radius,mass,dens,kepmag,feh from keplerstellar where st_delivname='q1_q17_dr25_stellar' "
     f"and kepid in ({','.join(kics)})")
get('https://exoplanetarchive.ipac.caltech.edu/TAP/sync?' + urllib.parse.urlencode({'query': q, 'format': 'csv'}), 'dr25_stellar_pass.csv')
PY
