#!/bin/bash
# Parse + validate a shards conf (as data) and export the result to the job env.  usage: shards_prepare.sh CONF
# Fails (exit 1) when PARTS or SHARD_SCRIPT is empty -- unless the conf says IDLE=1, which is the one explicit,
# announced way to make a push run a no-op (then PARTS must be empty and nothing else runs).
set -euo pipefail
conf=${1:?conf}
here=$(cd "$(dirname "$0")" && pwd)
envf=${GITHUB_ENV:-/dev/stdout}
SHARD_SCRIPT=; NSHARDS=; PARTS=; NPAR=; ARTIFACT_PREFIX=; PIP=; CBP_WORKERS=; IDLE=
# shellcheck source=scripts/oracle/conf.sh
. "$here/conf.sh"
read_conf "$conf" SHARD_SCRIPT NSHARDS PARTS NPAR ARTIFACT_PREFIX PIP CBP_WORKERS IDLE || { echo "::error::$conf rejected"; exit 1; }
err() { echo "::error::$conf: $*"; exit 1; }
case "$IDLE" in
  '' | 0) ;;
  1)
    [ -z "$PARTS" ] || err "IDLE=1 but PARTS is set (\"$PARTS\"): remove one of them"
    echo "::notice::idle: no parts configured ($conf has IDLE=1); nothing was run"
    echo "IDLE=1" >> "$envf"
    exit 0 ;;
  *) err "IDLE must be 1 or empty/0, got '$IDLE'" ;;
esac
[ -n "$PARTS" ] || err "PARTS is empty (set IDLE=1 for an intentional no-op)"
[ -n "$SHARD_SCRIPT" ] || err "SHARD_SCRIPT is empty (set IDLE=1 for an intentional no-op)"
[[ $SHARD_SCRIPT =~ ^scripts/[A-Za-z0-9_./-]+$ && $SHARD_SCRIPT != *..* ]] || err "SHARD_SCRIPT must be a path under scripts/ (got '$SHARD_SCRIPT')"
{ [ -f "$SHARD_SCRIPT" ] && [ -x "$SHARD_SCRIPT" ]; } || err "SHARD_SCRIPT $SHARD_SCRIPT is not an executable file in the checkout"
[[ $NSHARDS =~ ^[1-9][0-9]{0,2}$ ]] || err "NSHARDS must be a positive integer (got '$NSHARDS')"
[[ $NPAR =~ ^[1-9][0-9]?$ ]] || err "NPAR must be an integer 1-99 (got '$NPAR')"
[[ $ARTIFACT_PREFIX =~ ^[A-Za-z0-9][A-Za-z0-9_-]{0,40}$ ]] || err "ARTIFACT_PREFIX must match [A-Za-z0-9][A-Za-z0-9_-]* (got '$ARTIFACT_PREFIX')"
[ -z "$CBP_WORKERS" ] || [[ $CBP_WORKERS =~ ^[1-9][0-9]?$ ]] || err "CBP_WORKERS must be an integer 1-99"
declare -A seen=()
for p in $PARTS; do
  [[ $p =~ ^[0-9]{1,2}$ ]] || err "PARTS entry '$p' is not a number"
  p=$((10#$p))
  [ "$p" -le 31 ] || err "part $p > 31: the upload steps support parts 0-31"
  [ "$p" -lt "$NSHARDS" ] || err "part $p >= NSHARDS $NSHARDS"
  [ -z "${seen[$p]:-}" ] || err "part $p listed twice"
  seen[$p]=1
done
for k in $PIP; do
  grep -qiE "^${k//[^A-Za-z0-9_.-]/}==" "$here/requirements-cpu.txt" || err "PIP package '$k' is not in the hash-pinned scripts/oracle/requirements-cpu.txt"
done
{
  echo "SHARD_SCRIPT=$SHARD_SCRIPT"; echo "NSHARDS=$NSHARDS"; echo "NPAR=$NPAR"; echo "ARTIFACT_PREFIX=$ARTIFACT_PREFIX"
  echo "PARTS=$(for p in $PARTS; do printf '%s ' "$((10#$p))"; done | sed 's/ $//')"
  [ -z "$CBP_WORKERS" ] || echo "CBP_WORKERS=$CBP_WORKERS"
  for p in "${!seen[@]}"; do echo "WANT_$p=1"; done
} >> "$envf"
echo "conf ok: parts [$PARTS] x $NSHARDS shards, $NPAR at a time, script $SHARD_SCRIPT"
