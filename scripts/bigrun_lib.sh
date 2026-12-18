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
