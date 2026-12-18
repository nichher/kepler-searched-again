#!/bin/bash
# vq5: vetter queue v2.5 270cef50 on held-out DR25, inverted false alarms and the target planets, with contiguous noise windows
# (v25) and without (v25nc, VET_NOISE_CONTIG=0); the rows are re-scored offline under each verdict variant. v2.4 rows: run vq4.
set -o pipefail
mkdir -p "$OUT"; N=22; F=tools/analysis/vet_periodic_v25.py
IN=data/revet/heldout/heldout_all.csv; C=data/lists/scorecard_fainv10k_cands.csv
for i in $(seq 0 $((N - 1))); do head -1 $IN > /tmp/vq_ho$i.csv; tail -n +2 $IN | awk -F, -v n=$N -v i=$i '$1 % n == i' >> /tmp/vq_ho$i.csv
  head -1 $C > /tmp/vq_fa$i.csv; tail -n +2 $C | awk -v n=$N -v i=$i '(NR - 1) % n == i' >> /tmp/vq_fa$i.csv; done
for v in v25 v25nc; do
  NC=1; [ $v = v25nc ] && NC=0
  VET_NOISE_CONTIG=$NC $PY $F data/revet/heldout/vq_targets.csv --outdir $OUT/tg_$v --cache $CACHE --min-events 3 --known data/known/dr25_koi_ephem.csv > /tmp/vq_tg_$v.txt 2>&1; tail -1 /tmp/vq_tg_$v.txt
  seq 0 $((N - 1)) | VET_NOISE_CONTIG=$NC nice -n 19 xargs -P $N -I{} bash -c "\$PY $F /tmp/vq_ho{}.csv --outdir \$OUT/ho_$v/s{} --cache \$CACHE --min-events 3 --known data/known/dr25_koi_ephem.csv > /tmp/vq_hol_${v}_{}.txt 2>&1; tail -1 /tmp/vq_hol_${v}_{}.txt"
  seq 0 $((N - 1)) | VET_NOISE_CONTIG=$NC VET_TRANSFORM=invert nice -n 19 xargs -P $N -I{} bash -c "\$PY $F /tmp/vq_fa{}.csv --outdir \$OUT/fa_$v/s{} --cache \$CACHE --min-events 3 --known data/known/dr25_koi_ephem.csv > /tmp/vq_fal_${v}_{}.txt 2>&1; tail -1 /tmp/vq_fal_${v}_{}.txt"
  for s in ho fa tg; do n=$(cat $OUT/${s}_$v/metrics.csv $OUT/${s}_$v/s*/metrics.csv 2>/dev/null | grep -c ',1,\|.'); echo "$v $s rows+headers $n"; done
done
find "$OUT" -name '*.png' -delete     # keep the artifact small: metrics only
