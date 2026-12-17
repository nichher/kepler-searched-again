#!/bin/bash
# Held-out DR25 check on the Oracle runner: vetter v2.3 vs v2.4 on data/revet/heldout/heldout_all.csv (main01+02 det=1 TCEs
# matched to KOIs: 438 confirmed, 590 false positives; stars not in s20k), --known = all DR25 KOIs, as the v2.1/v2.2
# held-out checks. Same summary as .github/workflows/heldout.yml on branch vet-heldout.
set -o pipefail
N=22
IN=data/revet/heldout/heldout_all.csv
for i in $(seq 0 $((N - 1))); do head -1 $IN > /tmp/ho_in$i.csv; tail -n +2 $IN | awk -F, -v n=$N -v i=$i '$1 % n == i' >> /tmp/ho_in$i.csv; done
for v in v23 v24; do
  f=tools/analysis/vet_periodic.py; [ $v = v23 ] && f=tools/analysis/vet_periodic_v23.py
  seq 0 $((N - 1)) | nice -n 19 xargs -P $N -I{} bash -c "\$PY $f /tmp/ho_in{}.csv --outdir all/$v/shard{} --cache \$CACHE --min-events 3 --known data/known/dr25_koi_ephem.csv > /tmp/ho_log_${v}_{}.txt 2>&1; tail -1 /tmp/ho_log_${v}_{}.txt"
done
$PY scripts/analysis/heldout_summary.py 2>&1 | tee "$OUT/heldout_summary.txt"
