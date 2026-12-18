#!/bin/bash
# Vetter queue V05 (branch vetter-queue 77e545ae) vs nasa-gpu v2.4 (b8c06e77) on the Oracle runner: held-out DR25
# (438 confirmed, 590 FPs, --known all DR25 KOIs), inverted false alarms (fainv10k, 2,235) and the scorecard (8 per quiet star).
set -o pipefail
mkdir -p "$OUT"; N=22
declare -A F=([v24]=tools/analysis/vet_periodic_v24b.py [v25]=tools/analysis/vet_periodic_v25.py)
echo "################ heldout"
IN=data/revet/heldout/heldout_all.csv
for i in $(seq 0 $((N - 1))); do head -1 $IN > /tmp/vq_ho$i.csv; tail -n +2 $IN | awk -F, -v n=$N -v i=$i '$1 % n == i' >> /tmp/vq_ho$i.csv; done
for v in v24 v25; do
  f=${F[$v]}
  seq 0 $((N - 1)) | nice -n 19 xargs -P $N -I{} bash -c "\$PY $f /tmp/vq_ho{}.csv --outdir \$OUT/ho_$v/s{} --cache \$CACHE --min-events 3 --known data/known/dr25_koi_ephem.csv > /tmp/vq_hol_${v}_{}.txt 2>&1; tail -1 /tmp/vq_hol_${v}_{}.txt"
done
echo "################ targets"
for v in v24 v25; do $PY ${F[$v]} data/revet/heldout/vq_targets.csv --outdir $OUT/tg_$v --cache $CACHE --min-events 3 --known data/known/dr25_koi_ephem.csv > /tmp/vq_tg_$v.txt 2>&1; tail -1 /tmp/vq_tg_$v.txt; done
echo "################ fa"
C=data/lists/scorecard_fainv10k_cands.csv
for i in $(seq 0 $((N - 1))); do head -1 $C > /tmp/vq_fa$i.csv; tail -n +2 $C | awk -v n=$N -v i=$i '(NR - 1) % n == i' >> /tmp/vq_fa$i.csv; done
for v in v24 v25; do
  f=${F[$v]}
  seq 0 $((N - 1)) | VET_TRANSFORM=invert nice -n 19 xargs -P $N -I{} bash -c "\$PY $f /tmp/vq_fa{}.csv --outdir \$OUT/fa_$v/s{} --cache \$CACHE --min-events 3 --known data/known/dr25_koi_ephem.csv > /tmp/vq_fal_${v}_{}.txt 2>&1; tail -1 /tmp/vq_fal_${v}_{}.txt"
done
$PY scripts/analysis/vq_summary.py "$OUT" 2>&1 | tee "$OUT/vq_summary.txt"
echo "################ scorecard"
PER=8
grep -v '^#' data/lists/scorecard_quiet600.txt | grep -v '^\s*$' > /tmp/vq_sco_all.txt
for i in $(seq 0 $((N - 1))); do awk -v n=$N -v i=$i '(NR - 1) % n == i' /tmp/vq_sco_all.txt > /tmp/vq_sco_$i.txt; done
seq 0 $((N - 1)) | nice -n 19 xargs -P $N -I{} bash -c \
  "\$PY tools/analysis/vet_scorecard.py /tmp/vq_sco_{}.txt \$OUT/inj{}.csv --seed \$((20330000 + {})) --per-star $PER \
     --cache \$CACHE --versions v24=tools/analysis/vet_periodic_v24b.py,v25=tools/analysis/vet_periodic_v25.py > /tmp/vq_scol{}.txt 2>&1; tail -1 /tmp/vq_scol{}.txt"
$PY tools/analysis/scorecard_summary.py --inj "$OUT/inj*.csv" --stars data/lists/scorecard_quiet600.txt --per-star $PER 2>&1 | tee "$OUT/scorecard_summary.txt"
