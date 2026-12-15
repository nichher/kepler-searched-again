#!/bin/bash
# One share of a stage's star list, with replacement: run scripts/vast_bench.sh and, if the machine never
# got going (exit 2: no offer or create failed; exit 3: never reachable, upload failed or runner did not
# start; in all of these nothing was searched), rent another one, first the same GPU type at a later offer
# rank, then the types in FALLBACK_GPUS. main05 (2026-12-15) lost 6 of 12 shares this way: 4 machines never
# answered SSH and 2 types had no offer. A share whose machine ran (exit 0) is never retried here.
# Usage: vast_machine.sh GPU STARLIST RANK    env: as vast_bench.sh, plus FALLBACK_GPUS, MACHINE_TRIES (default 3; each failed try costs up to
# ~15 min of waiting for SSH, so keep RUN_MIN <= 180 with 3 tries inside the 360-min job)
set -u
GPU=$1; LIST=$2; RANK=$3
tries=${MACHINE_TRIES:-3}
cands=("$GPU:$RANK" "$GPU:$((RANK + 6))")
for f in ${FALLBACK_GPUS:-RTX_4080 RTX_4070_Ti RTX_3090}; do cands+=("$f:$RANK"); done
for ((k = 0; k < tries && k < ${#cands[@]}; k++)); do
  g=${cands[$k]%%:*}; r=${cands[$k]##*:}
  [ "$k" -eq 0 ] || echo "[replace] share $(basename "$LIST"): try $((k + 1)) of $tries with $g (offer rank $r)"
  bash scripts/vast_bench.sh "$g" "$LIST" "$r"
  rc=$?
  case $rc in
    2|3) sleep 15; continue;;
    *) exit $rc;;
  esac
done
echo "[replace] share $(basename "$LIST"): no machine came up after $tries tries; its stars go to the retry list"
exit 4
