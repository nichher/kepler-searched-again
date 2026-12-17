#!/bin/bash
# DR25 false positives flagged only "not transit-like" that pass vetter v2.2: current KOI status, stellar
# properties, stacked difference images.
set -u
T="https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
curl -sS --max-time 300 "$T" --data-urlencode "query=select kepid,kepoi_name,kepler_name,koi_disposition,koi_pdisposition,koi_score,koi_period,koi_depth,koi_duration,koi_prad,koi_comment from cumulative where kepid in (6975129,8807057,7050060)" --data-urlencode "format=csv" | tee "$OUT/cumulative.csv"
curl -sS --max-time 300 "$T" --data-urlencode "query=select kepid,teff,logg,radius,mass,dens,kepmag from keplerstellar where kepid in (6975129,8807057,7050060) and st_delivname='q1_q17_dr25_stellar'" --data-urlencode "format=csv" | tee "$OUT/stellar.csv"
while read k P E D; do
  python3 tools/analysis/diff_image_periodic.py $k $P $E $D --out "$OUT" --cache /tmp/c || echo "pdiff $k failed"
done <<'L'
6975129 37.8404232 54979.77624 6.408
8807057 97.991569 54967.675 4.665
7050060 22.0425953 54967.1281 15
L
