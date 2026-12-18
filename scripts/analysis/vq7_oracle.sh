#!/bin/bash
# vq7: vetter v2.6 (branch vetter-v26 02a91804: gated secondary, Welch odd/even, kbonus sec-mode) vs v2.5 final (63622b74 =
# vet_periodic_v25.py @ sec_mode raw + oe_mode emp). One vet() pass with v2.6 writes the rows of the held-out DR25 set,
# the inverted false alarms and the target planets (v2.5 final numbers: vq6 rows re-scored, 395/438, 78/590, 15/2235);
# verdict variants of v2.6 are re-scored offline from these rows (vq7_summary.py). Scorecard: v2.5 final vs v2.6.
set -o pipefail
mkdir -p "$OUT"; N=22
f=tools/analysis/vet_periodic_v26.py
IN=data/revet/heldout/heldout_all.csv; C=data/lists/scorecard_fainv10k_cands.csv
for i in $(seq 0 $((N - 1))); do head -1 $IN > /tmp/vq_ho$i.csv; tail -n +2 $IN | awk -F, -v n=$N -v i=$i '$1 % n == i' >> /tmp/vq_ho$i.csv
  head -1 $C > /tmp/vq_fa$i.csv; tail -n +2 $C | awk -v n=$N -v i=$i '(NR - 1) % n == i' >> /tmp/vq_fa$i.csv; done
v=v26
$PY $f data/revet/heldout/vq_targets.csv --outdir $OUT/tg_$v --cache $CACHE --min-events 3 --known data/known/dr25_koi_ephem.csv > /tmp/vq_tg_$v.txt 2>&1; tail -1 /tmp/vq_tg_$v.txt
seq 0 $((N - 1)) | nice -n 19 xargs -P $N -I{} bash -c "\$PY $f /tmp/vq_ho{}.csv --outdir \$OUT/ho_$v/s{} --cache \$CACHE --min-events 3 --known data/known/dr25_koi_ephem.csv > /tmp/vq_hol_${v}_{}.txt 2>&1; tail -1 /tmp/vq_hol_${v}_{}.txt"
seq 0 $((N - 1)) | VET_TRANSFORM=invert nice -n 19 xargs -P $N -I{} bash -c "\$PY $f /tmp/vq_fa{}.csv --outdir \$OUT/fa_$v/s{} --cache \$CACHE --min-events 3 --known data/known/dr25_koi_ephem.csv > /tmp/vq_fal_${v}_{}.txt 2>&1; tail -1 /tmp/vq_fal_${v}_{}.txt"
echo "$v rows done $(date -u +%H:%M)"
find "$OUT" -name '*.png' -delete
$PY scripts/analysis/vq7_summary.py "$OUT" 2>&1 | tee "$OUT/vq_summary.txt"
echo "################ scorecard"
PER=8; V5=tools/analysis/vet_periodic_v25.py; V6=$f
grep -v '^#' data/lists/scorecard_quiet600.txt | grep -v '^\s*$' > /tmp/vq_sco_all.txt
for i in $(seq 0 $((N - 1))); do awk -v n=$N -v i=$i '(NR - 1) % n == i' /tmp/vq_sco_all.txt > /tmp/vq_sco_$i.txt; done
VERS="v25=$V5@sec_mode:raw;oe_mode:emp,v26=$V6,v26raw=$V6@sec_mode:raw,v26scaled=$V6@sec_mode:scaled"
seq 0 $((N - 1)) | VERS="$VERS" nice -n 19 xargs -P $N -I{} bash -c \
  "\$PY tools/analysis/vet_scorecard.py /tmp/vq_sco_{}.txt \$OUT/inj{}.csv --seed \$((20330000 + {})) --per-star $PER \
     --cache \$CACHE --versions \"\$VERS\" > /tmp/vq_scol{}.txt 2>&1; tail -1 /tmp/vq_scol{}.txt"
$PY tools/analysis/scorecard_summary.py --inj "$OUT/inj*.csv" --stars data/lists/scorecard_quiet600.txt --per-star $PER 2>&1 | tee "$OUT/scorecard_summary.txt"
