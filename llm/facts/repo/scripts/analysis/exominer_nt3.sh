#!/bin/bash
# DR25 false positives that ExoMiner (ApJ 926, 120) scores >= 0.5, are still FALSE POSITIVE in the cumulative
# table, and were flagged only "not transit-like": status, stellar data, stacked difference images, null epochs.
# Epochs: MJD = BKJD + 54832.5.
set -u
pip install -q pandas >/dev/null 2>&1 || true
T="https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
K="10419797,9839062,8012732"
curl -sS --max-time 300 "$T" --data-urlencode "query=select kepid,kepoi_name,kepler_name,koi_disposition,koi_pdisposition,koi_score,koi_period,koi_depth,koi_duration,koi_prad,koi_impact,koi_comment from cumulative where kepid in ($K)" --data-urlencode "format=csv" | tee "$OUT/cumulative.csv"
curl -sS --max-time 300 "$T" --data-urlencode "query=select kepid,teff,logg,radius,mass,dens,kepmag from keplerstellar where kepid in ($K) and st_delivname='q1_q17_dr25_stellar'" --data-urlencode "format=csv" | tee "$OUT/stellar.csv"
while read k P E D; do
  python3 tools/analysis/diff_image_periodic.py $k $P $E $D --out "$OUT" --cache /tmp/c || echo "pdiff $k failed"
  python3 scripts/analysis/vet_null.py $k $P $E $D > "$OUT/${k}_null.txt" 2>&1 || echo "null $k failed"; tail -5 "$OUT/${k}_null.txt"
done <<'L'
10419797 87.140633 55001.762 18.11
9839062 424.623345 55050.75955 9.666
8012732 431.51734 55224.19732 16.42
L
