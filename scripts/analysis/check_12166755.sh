#!/bin/bash
# KIC 12166755 (the one periodic pass of the pilot vetting: P 22.91204228 d, epoch MJD 54964.7776, 2.5 h, 337 ppm).
# 1. Stacked pixel difference image over every transit (and Kepler-7 b as an on-target check).
# 2. Catalogue rows: DR25 stellar, KOI (cumulative), DR25 TCE, DR25 inverted/scrambled are in the repo already;
#    Gaia DR3 sources within 20 arcsec.
# 3. Expected duration for the DR25 stellar density (stellar_density.py).
set -u
python3 tools/analysis/diff_image_periodic.py 12166755 22.91204228 54970.907567 2.5 --out "$OUT" --cache /tmp/c \
  || echo "12166755 pdiff failed"
python3 tools/analysis/diff_image_periodic.py 5780885 4.885488596 54966.777 5.16 --out "$OUT" --cache /tmp/c \
  || echo "Kepler-7 pdiff failed"
q() {  # $1 = file name, $2 = ADQL
  python3 - "$1" "$2" <<'PY'
import sys, urllib.parse, urllib.request
name, adql = sys.argv[1], sys.argv[2]
url = 'https://exoplanetarchive.ipac.caltech.edu/TAP/sync?' + urllib.parse.urlencode({'query': adql, 'format': 'csv'})
try:
    txt = urllib.request.urlopen(url, timeout=120).read().decode()
except Exception as e:
    txt = f'error: {e}\n'
open(f"{__import__('os').environ['OUT']}/{name}", 'w').write(txt)
print(name); print(txt[:2000])
PY
}
q stellar_12166755.csv "select * from keplerstellar where kepid=12166755 and st_delivname='q1_q17_dr25_stellar'"
q koi_12166755.csv "select kepoi_name,koi_disposition,koi_pdisposition,koi_period,koi_depth from cumulative where kepid=12166755"
q tce_12166755.csv "select * from q1_q17_dr25_tce where kepid=12166755"
python3 - <<'PY'
import os, sys, csv, io, json, urllib.parse, urllib.request
sys.path.insert(0, 'tools/analysis')
import stellar_density as sd
out = os.environ['OUT']
rows = list(csv.DictReader(open(f'{out}/stellar_12166755.csv')))
if not rows:
    print('no DR25 stellar row'); sys.exit(0)
r = rows[0]
print({k: r.get(k) for k in ('teff', 'logg', 'radius', 'mass', 'dens', 'kepmag', 'ra', 'dec')})
rho, ep, em = sd.rho_from_row(r)[:3]
res = {'rho': rho, 'rho_err': [ep, em]}
for name, rr in (('rho', rho), ('rho_low', rho - em), ('rho_high', rho + ep)):
    if rr and rr > 0:
        res[name + '_t14_b0_h'] = sd.t14_expected(22.91204, rr, 0.0, depth=337e-6)
        res[name + '_flag'] = sd.duration_flag(22.91204, 2.5, rr, depth=337e-6)
        for b in (0.5, 0.8, 0.9, 0.95):
            res[f'{name}_t14_b{b}_h'] = sd.t14_expected(22.91204, rr, b, depth=337e-6)
print(json.dumps(res, indent=1, default=str))
json.dump(res, open(f'{out}/duration_12166755.json', 'w'), indent=1, default=str)
# Gaia DR3 cone, 20 arcsec
ra, dec = float(r['ra']), float(r['dec'])
adql = (f"select source_id, ra, dec, phot_g_mean_mag, ruwe, ipd_frac_multi_peak, non_single_star, "
        f"DISTANCE(POINT({ra},{dec}), POINT(ra,dec))*3600 as sep from gaiadr3.gaia_source "
        f"where 1=CONTAINS(POINT(ra,dec), CIRCLE({ra},{dec},{20/3600})) order by sep")
url = 'https://gea.esac.esa.int/tap-server/tap/sync?' + urllib.parse.urlencode(
    {'REQUEST': 'doQuery', 'LANG': 'ADQL', 'FORMAT': 'csv', 'QUERY': adql})
try:
    txt = urllib.request.urlopen(url, timeout=120).read().decode()
except Exception as e:
    txt = f'error: {e}\n'
open(f'{out}/gaia_12166755.csv', 'w').write(txt)
print(txt[:3000])
PY
