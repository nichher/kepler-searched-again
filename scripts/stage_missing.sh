#!/bin/bash
# Stage-level retry list (RunPod and Vast): res/results/STAGE/missing_all.txt = every source of the stage's LIST
# (from shards.conf, or LIST=... in the environment) without a result file in ANY verified batch or live copy of the
# stage. Unlike the per-pod missing.txt, this also covers a pod that vanished from the API (host lost, deleted by
# hand or by the kill trial) before the collector could list its shard. The next stage is LIST=<that file>.
# Usage: scripts/stage_missing.sh STAGE [RES_DIR=res]   -> prints "listed N, have M, missing K"
set -u -o pipefail
STAGE=$1; R=${2:-res}; D=$R/results/$STAGE
[ -d "$D" ] || { echo "no $D"; exit 1; }
L=${LIST:-$(sed -n '1s/^LIST=\([^ ]*\) .*$/\1/p' "$D/shards.conf" 2>/dev/null)}
[ -n "$L" ] && [ -f "$L" ] || { echo "stage list not found (shards.conf LIST or env LIST)"; exit 1; }
grep -E '^[0-9]+$' "$L" | sed -E 's/^0+([0-9])/\1/' | sort -u > /tmp/sm_list.txt
{ for t in "$D"/*/batches/*.tgz; do [ -e "$t" ] && tar tzf "$t" 2>/dev/null; done
  find "$D" -path '*/live/stars/*.txt' 2>/dev/null | sed 's,.*/live/,,'; } \
  | sed -n 's,^stars/\([0-9]*\)\.txt$,\1,p' | sed -E 's/^0+([0-9])/\1/' | sort -u > /tmp/sm_have.txt
comm -23 /tmp/sm_list.txt /tmp/sm_have.txt > "$D/missing_all.txt"
echo "listed $(wc -l < /tmp/sm_list.txt), have $(comm -12 /tmp/sm_list.txt /tmp/sm_have.txt | wc -l), missing $(wc -l < "$D/missing_all.txt") -> $D/missing_all.txt"
