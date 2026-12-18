#!/bin/bash
# Run all configured parts (NPAR at a time) and fail the step if ANY part failed.  usage: shards_run.sh
# env (from shards_prepare.sh): PY SHARD_SCRIPT NSHARDS PARTS NPAR ARTIFACT_PREFIX [CBP_WORKERS]
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
: "${PY:?}" "${SHARD_SCRIPT:?}" "${NSHARDS:?}" "${PARTS:?}" "${NPAR:?}" "${ARTIFACT_PREFIX:?}"
nproc; free -g | head -2
OUT=$PWD/out; LOGDIR=$(mktemp -d "${RUNNER_TEMP:-/tmp}/osl.XXXXXX")
rm -rf "${OUT:?}"; mkdir -p "$OUT"; : > "$LOGDIR/failed.txt"
export PY SHARD_SCRIPT NSHARDS OUT ARTIFACT_PREFIX LOGDIR
[ -z "${CBP_WORKERS:-}" ] || export CBP_WORKERS
start=$(date +%s)
xrc=0
read -ra plist <<< "$PARTS"
printf "%s\n" "${plist[@]}" | nice -n 10 xargs -P "$NPAR" -n 1 "$here/run_part.sh" || xrc=$?
echo "== wall $(( $(date +%s) - start )) s (xargs rc $xrc)"
failed=""
for p in "${plist[@]}"; do
  if grep -qx "$p" "$LOGDIR/failed.txt" || [ ! -f "$OUT/$ARTIFACT_PREFIX$p/DONE" ]; then failed="$failed $p"; fi
done
if [ -n "$failed" ] || [ "$xrc" -ne 0 ]; then
  echo "::error::FAILED PARTS:${failed:- (none identified, xargs rc $xrc)}; logs in the FAILED-$ARTIFACT_PREFIX<N> artifacts"
  for p in $failed; do echo "--- part $p (tail of log) ---"; tail -n 8 "$LOGDIR/log$p.txt" 2>/dev/null || true; done
  exit 1
fi
echo "all parts complete:$(printf " %s" "${plist[@]}")"
