#!/bin/bash
# Shared helpers for the Vast big run (sourced by scripts/kbonus_vast_machine.sh, scripts/stage_missing.sh,
# scripts/bigrun_gate.sh and .github/workflows/bigrun-vast.yml). No side effects when sourced.

# Minutes one machine can need end to end: ~15 setup + RUN_MIN of searching + the last star (STAR_TIMEOUT, from
# POD_ENV or the environment) + 20 copying back (+ 30 on-machine vetting with KB_VET=1). The self-destroy guard
# (HOURS) must be at least this, or the machine deletes itself with the results on it (injB, 2026-12-14).
br_need_min() {
  local st vet=0
  st=$(echo "${POD_ENV:-}" | grep -oE 'STAR_TIMEOUT=[0-9]+' | cut -d= -f2); st=${st:-${STAR_TIMEOUT:-3600}}
  echo "${POD_ENV:-}" | grep -qE '(^| )KB_VET=1( |$)' && vet=30
  echo $(( 15 + ${RUN_MIN:-30} + st / 60 + 20 + vet ))
}

# Verified batches of one machine directory: every bNNNN listed in its batches.txt ("name size sha256 count", as
# printed by scripts/pod_batch.sh on the machine) whose local .tgz has that size and sha256. Prints their paths.
# An archive that is not listed, or whose checksum does not match (truncated / corrupt copy), is never printed.
br_verified_batches() {
  local m=$1 b size sha _n f
  [ -f "$m/batches.txt" ] || return 0
  while read -r b size sha _n; do
    [[ "$b" =~ ^b[0-9]{4}$ && "$size" =~ ^[0-9]+$ && "$sha" =~ ^[0-9a-f]{64}$ ]] || continue
    f="$m/batches/$b.tgz"
    [ -f "$f" ] && [ "$(stat -c %s "$f")" = "$size" ] || continue
    [ "$(sha256sum < "$f" | cut -c1-64)" = "$sha" ] && echo "$f"
  done < "$m/batches.txt"
}

# Every provider call is bounded (review 2026-12-18: a hung `vastai show instance` could eat the whole job budget).
# VAST_TIMEOUT (s, default 120) per call; -k so a CLI that ignores TERM is killed too.
V() { timeout -k 10 "${VAST_TIMEOUT:-120}" vastai "$@"; }

# Marker that a destroy could not be confirmed. Written under res/results/$STAGE/ (a FILE there, never a subdirectory:
# every subdirectory of the stage dir is a machine) so it is part of the artifact and found by the stage summary and the
# workflow's cleanup even when the machine's own directory does not exist yet. $1 = label, $2 = instance id, $3 = text.
br_mark_unconfirmed() {
  local dir=${BR_MARK_DIR:-res/results/${STAGE:-unknown}}
  mkdir -p "$dir" 2>/dev/null
  echo "$(date -u +%FT%TZ) $2 $3" >> "$dir/DESTROY_UNCONFIRMED.$1.$2" 2>/dev/null \
    || echo "::error::could not write the DESTROY_UNCONFIRMED marker for instance $2 under $dir"
  echo "::error::destroy of instance $2 ($1) NOT confirmed: $3"
}

# Download guard (review 2026-12-18: Vast cannot hard-cap download traffic, only the per-GB price can be filtered).
# br_dl_used_gb JSON RX_BYTES: GB downloaded so far = the larger of the instance record's inet_down_billed (Vast reports
# KB) and the machine's own received bytes (RX_BYTES, from /proc/net/dev; empty if unreadable). Prints 0 if neither is known.
br_dl_used_gb() {
  local kb rx=${2:-}
  kb=$(echo "$1" | jq -r '(.inet_down_billed // 0) | numbers' 2>/dev/null); kb=${kb:-0}
  [[ "$rx" =~ ^[0-9]+$ ]] || rx=0
  echo "$kb $rx" | awk '{a=$1/1e6; b=$2/1e9; printf "%.3f\n", (a > b ? a : b)}'
}
# br_dl_over USED_GB PRICE_PER_GB SHARE_USD: exit 0 if USED_GB x PRICE exceeds this machine's share of the download budget.
br_dl_over() { awk -v u="$1" -v p="$2" -v s="$3" 'BEGIN{exit !(s != "" && u * p > s + 0)}'; }
