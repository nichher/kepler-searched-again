#!/bin/bash
# Extra vetter-scorecard injections on the Oracle runner (24 vCPU): 4 more injections per quiet star (on + off-target
# each), v2.3 vs v2.4 (vet-scorecard (Code Router review fixes, photocentre model), with the CROWDSAP and per-cadence centroid fixes), seeds distinct from
# the hosted scorecard run (20261216+shard), so the two sets can be pooled. Summary printed to the log.
set -o pipefail
mkdir -p "$OUT"
N=22; PER=8
grep -v '^#' data/lists/scorecard_quiet600.txt | grep -v '^\s*$' > /tmp/sco_all.txt
for i in $(seq 0 $((N - 1))); do awk -v n=$N -v i=$i '(NR - 1) % n == i' /tmp/sco_all.txt > /tmp/sco_$i.txt; done
start=$(date +%s)
seq 0 $((N - 1)) | nice -n 19 xargs -P $N -I{} bash -c \
  "\$PY tools/analysis/vet_scorecard.py /tmp/sco_{}.txt \$OUT/inj{}.csv --seed \$((20290000 + {})) --per-star $PER \
     --cache \$CACHE \
     --versions v23=tools/analysis/vet_periodic_v23.py,v24=tools/analysis/vet_periodic.py > /tmp/sco_log{}.txt 2>&1; tail -1 /tmp/sco_log{}.txt"
echo "== wall $(( $(date +%s) - start )) s"
$PY tools/analysis/scorecard_summary.py --inj "$OUT/inj*.csv" --stars data/lists/scorecard_quiet600.txt --per-star $PER 2>&1 | tee "$OUT/summary.txt"
ls "$OUT"/inj*.csv | wc -l
