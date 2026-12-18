#!/bin/bash
# vq6: vetter queue v2.5 (vetter-queue 270cef50) vs v2.4 (b8c06e77). One vet() pass per version writes the metric rows of
# the held-out DR25 set, the inverted false alarms and the target planets; the verdict variants (secondary / odd-even /
# phase-0.5 / centroid / snr modes from the MAI-2 and Gemini reviews) are re-scored offline from the v2.5 rows. The scorecard
# shares one vet() per injection between the v2.5 variants (vet_scorecard name=path@key:value).
set -o pipefail
mkdir -p "$OUT"; N=22
declare -A F=([v24]=tools/analysis/vet_periodic_v24b.py [v25]=tools/analysis/vet_periodic_v25.py)
IN=data/revet/heldout/heldout_all.csv; C=data/lists/scorecard_fainv10k_cands.csv
for i in $(seq 0 $((N - 1))); do head -1 $IN > /tmp/vq_ho$i.csv; tail -n +2 $IN | awk -F, -v n=$N -v i=$i '$1 % n == i' >> /tmp/vq_ho$i.csv
  head -1 $C > /tmp/vq_fa$i.csv; tail -n +2 $C | awk -v n=$N -v i=$i '(NR - 1) % n == i' >> /tmp/vq_fa$i.csv; done
for v in v25 v24; do
  f=${F[$v]}
  $PY $f data/revet/heldout/vq_targets.csv --outdir $OUT/tg_$v --cache $CACHE --min-events 3 --known data/known/dr25_koi_ephem.csv > /tmp/vq_tg_$v.txt 2>&1; tail -1 /tmp/vq_tg_$v.txt
  seq 0 $((N - 1)) | nice -n 19 xargs -P $N -I{} bash -c "\$PY $f /tmp/vq_ho{}.csv --outdir \$OUT/ho_$v/s{} --cache \$CACHE --min-events 3 --known data/known/dr25_koi_ephem.csv > /tmp/vq_hol_${v}_{}.txt 2>&1; tail -1 /tmp/vq_hol_${v}_{}.txt"
  seq 0 $((N - 1)) | VET_TRANSFORM=invert nice -n 19 xargs -P $N -I{} bash -c "\$PY $f /tmp/vq_fa{}.csv --outdir \$OUT/fa_$v/s{} --cache \$CACHE --min-events 3 --known data/known/dr25_koi_ephem.csv > /tmp/vq_fal_${v}_{}.txt 2>&1; tail -1 /tmp/vq_fal_${v}_{}.txt"
  echo "$v rows done $(date -u +%H:%M)"
done
find "$OUT" -name '*.png' -delete
$PY scripts/analysis/vq_summary.py "$OUT" 2>&1 | tee "$OUT/vq_summary.txt"
echo "################ scorecard"
PER=8; V=tools/analysis/vet_periodic_v25.py
M='oe_mode:emp;ph05_mode:scaled;cen_mode:cal'
grep -v '^#' data/lists/scorecard_quiet600.txt | grep -v '^\s*$' > /tmp/vq_sco_all.txt
for i in $(seq 0 $((N - 1))); do awk -v n=$N -v i=$i '(NR - 1) % n == i' /tmp/vq_sco_all.txt > /tmp/vq_sco_$i.txt; done
VERS="v24=tools/analysis/vet_periodic_v24b.py,v25=$V,v25tier=$V@sec_mode:tier,v25raw=$V@sec_mode:raw,v25M=$V@sec_mode:raw;$M,v25Mt=$V@sec_mode:tier;$M,v25Ms=$V@sec_mode:raw;$M;snr_mode:cal"
seq 0 $((N - 1)) | VERS="$VERS" nice -n 19 xargs -P $N -I{} bash -c \
  "\$PY tools/analysis/vet_scorecard.py /tmp/vq_sco_{}.txt \$OUT/inj{}.csv --seed \$((20330000 + {})) --per-star $PER \
     --cache \$CACHE --versions \"\$VERS\" > /tmp/vq_scol{}.txt 2>&1; tail -1 /tmp/vq_scol{}.txt"
$PY tools/analysis/scorecard_summary.py --inj "$OUT/inj*.csv" --stars data/lists/scorecard_quiet600.txt --per-star $PER 2>&1 | tee "$OUT/scorecard_summary.txt"
