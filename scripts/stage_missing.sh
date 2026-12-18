#!/bin/bash
# Stage-level retry list (RunPod and Vast): res/results/STAGE/missing_all.txt = every source of the stage's LIST
# (from shards.conf, or LIST=... in the environment) without a result file in ANY verified batch or live copy of the
# stage. Unlike the per-pod missing.txt, this also covers a pod that vanished from the API (host lost, deleted by
# hand or by the kill trial) before the collector could list its shard. The next stage is LIST=<that file>.
# Partial sources (a pass with no result, a transient download/convert failure) are listed too, unless another copy
# of the same source is complete.
# Usage: scripts/stage_missing.sh STAGE [RES_DIR=res]
set -u -o pipefail
STAGE=$1; R=${2:-res}; D=$R/results/$STAGE
[ -d "$D" ] || { echo "no $D"; exit 1; }
L=${LIST:-$(sed -n '1s/^LIST=\([^ ]*\) .*$/\1/p' "$D/shards.conf" 2>/dev/null)}
[ -n "$L" ] && [ -f "$L" ] || { echo "stage list not found (shards.conf LIST or env LIST)"; exit 1; }
grep -E '^[0-9]+$' "$L" | sed -E 's/^0+([0-9])/\1/' | sort -u > /tmp/sm_list.txt
rm -rf /tmp/sm_x; mkdir -p /tmp/sm_x
for t in "$D"/*/batches/*.tgz; do [ -e "$t" ] && tar xzf "$t" -C /tmp/sm_x --wildcards 'stars/*.txt' 2>/dev/null; done
{ find /tmp/sm_x/stars -name '*.txt' 2>/dev/null; find "$D" -path '*/live/stars/*.txt' 2>/dev/null; } > /tmp/sm_files.txt
sed 's,.*/,,; s,\.txt$,,' /tmp/sm_files.txt | sed -E 's/^0+([0-9])/\1/' | sort -u > /tmp/sm_have.txt
# partial sources (big run): a pass without a result (timeout, stop-new) or a transient download / convert failure
xargs -r grep -l -E '^pass [a-z]+ (no-result|not-started)|^status [0-9]+ fail (download|convert)' < /tmp/sm_files.txt 2>/dev/null \
  | sed 's,.*/,,; s,\.txt$,,' | sed -E 's/^0+([0-9])/\1/' | sort -u > /tmp/sm_partial.txt
# a partial source counts only if no copy of it is complete (a live copy can predate the final batch)
xargs -r grep -L -E '^pass [a-z]+ (no-result|not-started)|^status [0-9]+ fail (download|convert)' < /tmp/sm_files.txt 2>/dev/null \
  | sed 's,.*/,,; s,\.txt$,,' | sed -E 's/^0+([0-9])/\1/' | sort -u > /tmp/sm_complete.txt
comm -23 /tmp/sm_partial.txt /tmp/sm_complete.txt > /tmp/sm_partial_only.txt
{ comm -23 /tmp/sm_list.txt /tmp/sm_have.txt; comm -12 /tmp/sm_list.txt /tmp/sm_partial_only.txt; } | sort -u > "$D/missing_all.txt"
echo "listed $(wc -l < /tmp/sm_list.txt), have $(comm -12 /tmp/sm_list.txt /tmp/sm_have.txt | wc -l), partial $(comm -12 /tmp/sm_list.txt /tmp/sm_partial_only.txt | wc -l), missing_all $(wc -l < "$D/missing_all.txt") -> $D/missing_all.txt"
