#!/bin/bash
# injfa_shard.sh LIST FIRST COUNT SHARDS SHARD STOP_EPOCH : this shard's injections of LIST (ids FIRST..FIRST+COUNT-1,
# every SHARDS-th line), each through scripts/injfa_one.sh, WORKERS (2) at a time; no new injection after STOP_EPOCH.
# Results: $R/results.jsonl (one JSON line per injection; star-level content: encrypted before upload).
# Prints only counters (no star-level content in the job log).
set -u
LIST=$1; FIRST=$2; COUNT=$3; SHARDS=$4; SHARD=$5; STOP=$6
HERE=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$R"; : >> "$R/results.jsonl"
awk -v f="$FIRST" -v c="$COUNT" -v n="$SHARDS" -v s="$SHARD" '!/^#/ && NF >= 10 && $1 >= f && $1 < f + c && ($1 - f) % n == s' "$LIST" > "$R/queue.txt"
echo "shard $SHARD: $(wc -l < "$R/queue.txt") injections queued, $(nproc) CPUs, workers ${WORKERS:-2}"
take() {   # next queue line (flock), empty when done
  ( flock 8; l=$(head -1 "$R/queue.txt"); [ -n "$l" ] && sed -i 1d "$R/queue.txt"; echo "$l" ) 8> "$R/queue.lock"
}
worker() {
  local w=$1 l
  while [ "$(date +%s)" -lt "$STOP" ]; do
    l=$(take); [ -n "$l" ] || break
    set -- $l
    t=$(date +%s)
    bash "$HERE/injfa_one.sh" "$1" "$2" "$3" "$4" "$5" "$6" "$7" "$8" "$9" "${10}"
    echo "[w$w $(date -u +%H:%M:%S)] done $(wc -l < "$R/results.jsonl") ($(( $(date +%s) - t )) s)"
  done
}
for w in $(seq 1 "${WORKERS:-2}"); do worker "$w" & sleep 20; done
wait
echo "shard $SHARD: $(wc -l < "$R/results.jsonl") results, $(wc -l < "$R/queue.txt") left in queue"
