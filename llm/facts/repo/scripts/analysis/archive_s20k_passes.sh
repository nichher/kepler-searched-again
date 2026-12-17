#!/bin/bash
# NASA Exoplanet Archive lookups for the 5 s20k vetting passes (2026-12-15): every KOI (cumulative table,
# all dispositions), confirmed planets, and DR25 / earlier TCEs on these stars.
set -u
K="9466571,5868059,11259686,3937814,9837828"
tap() { curl -sS --max-time 120 "https://exoplanetarchive.ipac.caltech.edu/TAP/sync" --data-urlencode "query=$1" --data-urlencode "format=csv" > "$OUT/$2.csv"; echo "== $2"; cat "$OUT/$2.csv"; }
tap "select kepid,kepoi_name,kepler_name,koi_disposition,koi_pdisposition,koi_period,koi_time0bk,koi_depth,koi_duration,koi_prad,koi_comment from cumulative where kepid in ($K)" cumulative
tap "select kepid,kepoi_name,koi_disposition,koi_period,koi_depth from q1_q17_dr24_koi where kepid in ($K)" dr24_koi
tap "select kepid,tce_plnt_num,tce_period,tce_time0bk,tce_depth,tce_max_mult_ev from q1_q16_tce where kepid in ($K)" q16_tce
tap "select kepid,kepoi_name,kepler_name from cumulative where kepoi_name like 'K00294.%' or kepoi_name like 'K04084.%'" koi_siblings
tap "select kepid,teff,logg,radius,kepmag,nconfp,nkoi,ntce,st_quarters from keplerstellar where kepid in ($K) and st_delivname='q1_q17_dr25_stellar'" stellar
