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
. "$(dirname "$0")/bigrun_lib.sh"
rm -rf /tmp/sm_x /tmp/sm_t; mkdir -p /tmp/sm_x
# Only verified batches count (review 2026-12-18): listed in the machine's batches.txt with a matching size and sha256,
# and extracted without a tar error. A truncated or corrupt archive used to add the names it still held as "done".
nb_ok=0; nb_skip=0; nb_tar=0
for m in "$D"/*/; do
  m=${m%/}; [ -d "$m/batches" ] || continue
  br_verified_batches "$m" > /tmp/sm_ok.lst
  for t in "$m"/batches/*.tgz; do
    [ -e "$t" ] || continue
    grep -qxF "$t" /tmp/sm_ok.lst || { echo "skipping unverified batch $t (not in batches.txt or checksum mismatch)"; nb_skip=$((nb_skip + 1)); }
  done
  while read -r t; do
    rm -rf /tmp/sm_t; mkdir -p /tmp/sm_t
    if tar xzf "$t" -C /tmp/sm_t --wildcards 'stars/*.txt'; then cp -a /tmp/sm_t/. /tmp/sm_x/; nb_ok=$((nb_ok + 1))
    else echo "skipping batch $t: tar failed"; nb_tar=$((nb_tar + 1)); fi
  done < /tmp/sm_ok.lst
done
rm -rf /tmp/sm_t
echo "batches: $nb_ok used, $nb_skip unverified, $nb_tar tar failures"
{ find /tmp/sm_x/stars -name '*.txt' 2>/dev/null; find "$D" -path '*/live/stars/*.txt' 2>/dev/null; } > /tmp/sm_files.txt
sed 's,.*/,,; s,\.txt$,,' /tmp/sm_files.txt | sed -E 's/^0+([0-9])/\1/' | sort -u > /tmp/sm_have.txt
# partial sources (big run): a pass without a result (timeout, stop-new) or a transient download / convert failure
xargs -r grep -l -E '^pass [a-z]+ (no-result|not-started)|^status [0-9]+ fail (download|convert)' < /tmp/sm_files.txt 2>/dev/null \
  | sed 's,.*/,,; s,\.txt$,,' | sed -E 's/^0+([0-9])/\1/' | sort -u > /tmp/sm_partial.txt
# a partial source counts only if no copy of it is complete (a live copy can predate the final batch)
xargs -r grep -L -E '^pass [a-z]+ (no-result|not-started)|^status [0-9]+ fail (download|convert)' < /tmp/sm_files.txt 2>/dev/null \
  | sed 's,.*/,,; s,\.txt$,,' | sed -E 's/^0+([0-9])/\1/' | sort -u > /tmp/sm_complete.txt
comm -23 /tmp/sm_partial.txt /tmp/sm_complete.txt > /tmp/sm_partial_only.txt
{ comm -23 /tmp/sm_list.txt /tmp/sm_have.txt; comm -12 /tmp/sm_list.txt /tmp/sm_partial_only.txt; } | sort -u > "$D/missing_all.txt.tmp" \
  && mv -f "$D/missing_all.txt.tmp" "$D/missing_all.txt" || { echo "could not write $D/missing_all.txt"; exit 1; }
echo "listed $(wc -l < /tmp/sm_list.txt), have $(comm -12 /tmp/sm_list.txt /tmp/sm_have.txt | wc -l), partial $(comm -12 /tmp/sm_list.txt /tmp/sm_partial_only.txt | wc -l), missing_all $(wc -l < "$D/missing_all.txt") -> $D/missing_all.txt"
# destroys that could not be confirmed (markers are files directly under the stage dir, written even before a machine dir exists)
nu=$(ls "$D"/DESTROY_UNCONFIRMED.* 2>/dev/null | wc -l)
[ "$nu" = 0 ] || { echo "::error::$nu UNCONFIRMED DESTROY marker(s) in $D: $(ls "$D"/DESTROY_UNCONFIRMED.* | sed 's,.*/,,' | tr '\n' ' ')"; }
