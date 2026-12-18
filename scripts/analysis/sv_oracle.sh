#!/bin/bash
# Second-opinion vetter inputs on the Oracle runner (vet-oracle-run, ORACLE_SCRIPT). The vetting step has already run
# vet_periodic.py on CANDIDATES (data/lists/dr25_labeled_tces.csv). This script folds the same rows, plus the main
# search's v2.4 passes (data/lists/sv_main_passes.csv), with tools/analysis/fold_views.py, in parallel shards.
# No --known: DR25 catalogue signals are neither masked nor counted (a blind search does not have the catalogue; masking
# them and counting n_other leaked the label, MAI-2 review 2026-12-18). The vetting step must likewise run without --known.
# Outputs in $OUT: views_labeled.csv, views_main.csv. Training and scoring are done offline (second_vetter.py).
set -o pipefail
N=22
fold() {   # fold <input csv> <output csv>
  local in=$1 out=$2 i
  for i in $(seq 0 $((N - 1))); do head -1 "$in" > /tmp/sv_in$i.csv; tail -n +2 "$in" | awk -v n=$N -v i=$i '(NR - 1) % n == i' >> /tmp/sv_in$i.csv; done
  seq 0 $((N - 1)) | nice -n 19 xargs -P $N -I{} bash -c \
    "\$PY tools/analysis/fold_views.py /tmp/sv_in{}.csv --out /tmp/sv_out{}.csv --cache \$CACHE > /tmp/sv_log{}.txt 2>&1; tail -1 /tmp/sv_log{}.txt"
  head -1 /tmp/sv_out0.csv > "$out"; for i in $(seq 0 $((N - 1))); do tail -n +2 /tmp/sv_out$i.csv >> "$out"; done
  echo "$out: $(($(wc -l < "$out") - 1)) rows, $(grep -c ',error: ' "$out") errors"
}
export PY CACHE
start=$(date +%s)
fold data/lists/dr25_labeled_tces.csv "$OUT/views_labeled.csv"
fold data/lists/sv_main_passes.csv "$OUT/views_main.csv"
echo "== fold wall $(( $(date +%s) - start )) s"
# the vetting step's diagnostic plots are not needed here and would make the artifact ~0.5 GB
find "$OUT/.." -name '*.png' -delete
