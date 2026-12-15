#!/bin/bash
# Data for the DR25 known-issues review (docs/dr25_known_issues.md):
# 1. DR25 stellar table columns (look for TPS timeout flags) and the stars whose search timed out.
# 2. DR25 KOI false positives with their Robovetter flags and score, to cross-match with our vetter passes.
set -u
T="https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
q() { curl -sS --max-time 300 "$T" --data-urlencode "query=$2" --data-urlencode "format=csv" > "$OUT/$1"; echo "$1: $(wc -l < "$OUT/$1") lines"; head -c 600 "$OUT/$1"; echo; }
q stellar_cols.csv "select column_name from TAP_SCHEMA.columns where table_name='keplerstellar'"
cat "$OUT/stellar_cols.csv" | tr '\n' ' '; echo
cols=$(grep -i -E 'timeout|tps' "$OUT/stellar_cols.csv" | tr -d '"' | paste -sd, -)
echo "timeout-like columns: $cols"
if [ -n "$cols" ]; then
  q dr25_tps_cols.csv "select kepid,$cols from keplerstellar where st_delivname='q1_q17_dr25_stellar'"
fi
q koi_cols.csv "select column_name from TAP_SCHEMA.columns where table_name='q1_q17_dr25_koi'"
cat "$OUT/koi_cols.csv" | tr '\n' ' '; echo
q dr25_koi_fp.csv "select kepid,kepoi_name,koi_pdisposition,koi_score,koi_fpflag_nt,koi_fpflag_ss,koi_fpflag_co,koi_fpflag_ec,koi_comment,koi_period,koi_time0bk,koi_duration,koi_depth,koi_model_snr from q1_q17_dr25_koi where koi_pdisposition='FALSE POSITIVE'"
