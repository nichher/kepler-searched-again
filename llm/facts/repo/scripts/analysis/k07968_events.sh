#!/bin/bash
# K07968.01 (KIC 9839062, DR25 P 424.623345 d, epoch MJD 55050.75955, 9.666 h; data/known/dr25_koi_ephem.csv):
# per-event depth/SNR, quality and rolling-band bits, aperture background and same-channel neighbours
# (tools/analysis/event_systematics.py). Run by vet-oracle.yml when vet.conf sets ORACLE_SCRIPT to this file.
# Second call: the ~9 % deep, ~22 h dips at BKJD 764.95 and 1189.58 (424.63 d apart; Kirk et al. 2016 EB
# catalogue lists the star with P 424.615 d), checked the same way.
set -u
PY=${PY:-python3}
$PY tools/analysis/event_systematics.py 9839062 424.623345 55050.75955 9.666 \
    --out "$OUT/k07968" --cache "${CACHE:-lc_cache}" --radius 0.35 --nmax 30
echo "== neighbours.csv"; cat "$OUT/k07968/neighbours.csv"
$PY tools/analysis/event_systematics.py 9839062 424.623345 55597.45 22 \
    --out "$OUT/k07968_deep" --cache "${CACHE:-lc_cache}" --radius 0.35 --nmax 30
