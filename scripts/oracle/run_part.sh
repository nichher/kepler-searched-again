#!/bin/bash
# Run one shard part for oracle-shards.yml / rockpro64-shards.yml and make its failure unmistakable.
# usage: run_part.sh PART      env: SHARD_SCRIPT NSHARDS OUT ARTIFACT_PREFIX LOGDIR (PY, CBP_WORKERS passed through)
# Contract with SHARD_SCRIPT: exit 0 AND write OUT/<ARTIFACT_PREFIX><PART>/DONE (last) only when the part is complete.
# Otherwise this removes OUT/<ARTIFACT_PREFIX><PART>, leaves OUT/FAILED-<ARTIFACT_PREFIX><PART>/ with logs only, records
# the part in LOGDIR/failed.txt and exits 1 (so xargs reports it).
set -uo pipefail
p=${1:?part}
: "${SHARD_SCRIPT:?}" "${NSHARDS:?}" "${OUT:?}" "${ARTIFACT_PREFIX:?}" "${LOGDIR:?}"
log=$LOGDIR/log$p.txt
d=$OUT/$ARTIFACT_PREFIX$p
f=$OUT/FAILED-$ARTIFACT_PREFIX$p
rc=0
"$SHARD_SCRIPT" "$p" "$NSHARDS" "$OUT" > "$log" 2>&1 || rc=$?
if [ "$rc" -eq 0 ] && [ ! -f "$d/DONE" ]; then
  rc=97
  echo "part $p: $SHARD_SCRIPT exited 0 but wrote no $d/DONE" >> "$log"
fi
echo "part $p rc $rc $(grep -E 'fetched|searched|complete|FAILED' "$log" | tr '\n' ' ')"
if [ "$rc" -ne 0 ]; then
  rm -rf "${d:?}"
  mkdir -p "$f"
  tail -n 3000 "$log" > "$f/log.txt"
  echo "rc=$rc" > "$f/RC"
  grep -iE 'error|exit|Traceback|FAILED' "$log" | tail -5
  printf '%s\n' "$p" >> "$LOGDIR/failed.txt"
  exit 1
fi
exit 0
