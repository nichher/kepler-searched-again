#!/bin/bash
# Gaia DR3 sources within 20 arcsec of each KIC in $KICS (positions from the Exoplanet Archive DR25 stellar table).
set -u
KICS="11259686 5868059"
for k in $KICS; do
python3 - "$k" "$OUT" <<'PY'
import sys, urllib.request, urllib.parse, csv, io
k, out = sys.argv[1], sys.argv[2]
def tap(url, q, extra):
    return urllib.request.urlopen(url + urllib.parse.urlencode(dict(extra, QUERY=q) if 'REQUEST' in extra else dict(extra, query=q)), timeout=120).read().decode()
s = tap('https://exoplanetarchive.ipac.caltech.edu/TAP/sync?', f"select kepid,ra,dec,kepmag from keplerstellar where kepid={k} and st_delivname='q1_q17_dr25_stellar'", {'format': 'csv'})
r = list(csv.DictReader(io.StringIO(s)))[0]; ra, dec = float(r['ra']), float(r['dec'])
print(k, ra, dec, 'kepmag', r['kepmag'])
adql = (f"select source_id, ra, dec, phot_g_mean_mag, bp_rp, parallax, ruwe, ipd_frac_multi_peak, non_single_star, "
        f"DISTANCE(POINT({ra},{dec}), POINT(ra,dec))*3600 as sep from gaiadr3.gaia_source "
        f"where 1=CONTAINS(POINT(ra,dec), CIRCLE({ra},{dec},{20/3600})) order by sep")
try:
    txt = tap('https://gea.esac.esa.int/tap-server/tap/sync?', adql, {'REQUEST': 'doQuery', 'LANG': 'ADQL', 'FORMAT': 'csv'})
except Exception as e:
    txt = f'error: {e}\n'
open(f'{out}/gaia_{k}.csv', 'w').write(txt); print(txt)
PY
done
