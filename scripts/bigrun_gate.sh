#!/bin/bash
# Spend gate of .github/workflows/bigrun-vast.yml (review 2026-12-18): ONE mode-aware check that runs before ANY paid
# step (ACTION=gputest and ACTION=bench). Nothing is rented unless it passes.
#   worst case = machines x attempts x (guard hours + BOOT_H) x all-in $/h cap  +  download ceiling
#   bench:   guard hours = max(HOURS, br_need_min / 60) -- computed HERE, the machines get exactly this and never raise
#            it (BR_GATED=1); all-in $/h cap = HOURLY_MAX (default BID_MAX on interruptible offers, MAX_RATE on
#            on-demand ones) and every rented offer is filtered by it (bid + storage resp. dph_total incl. storage);
#            download ceiling = max(DL_CAP, machines x attempts x hours x DL_GB_PER_H_MAX x DL_PRICE_MAX), offers with a
#            download price above DL_PRICE_MAX are not rented.
#   gputest: scripts/vast_gpu_test.sh: 1 on-demand machine per GPU entry, dph_total (incl. storage) <= MAX_RATE,
#            self-destroy after GT_HOURS (3 h); download ceiling DL_CAP.
#   BOOT_H (default 0.3 h): billing before the guard starts (create -> boot) plus the guard's own retries.
# Passes only if worst case <= STAGE_CAP (required) and credit >= MIN_CREDIT + worst case (the credit must be read
# successfully), and if the run fits the job's time (HARD_BY = JOB_T0 + (JOB_TIMEOUT_MIN - POST_MIN) min, POST_MIN
# for the retry list, cleanup and artifact upload).
# Env: the settings of bigrun-vast.conf (sourced by the caller), JOB_T0, JOB_TIMEOUT_MIN. Writes GATE_* and HARD_BY
# to $GITHUB_ENV (or stdout without it). Exit 0 = pass (or nothing paid), 1 = refused.
set -u -o pipefail
. "$(dirname "$0")/bigrun_lib.sh"
out=${GITHUB_ENV:-/dev/stdout}
ACTION=${ACTION:-offers}
case "$ACTION" in gputest|bench) ;; *) echo "ACTION=$ACTION: nothing paid, no gate needed"; echo "GATE_PAID=0" >> "$out"; exit 0;; esac
fail() { echo "::error::spend gate: $*; nothing rented"; exit 1; }
num() { [[ "${1:-}" =~ ^[0-9]+(\.[0-9]+)?$ ]]; }
ge() { [ "$(echo "$1 >= $2" | bc -l)" = 1 ]; }
n=$(echo ${GPUS:-} | wc -w); [ "$n" -gt 0 ] || fail "GPUS is empty"
num "${STAGE_CAP:-}" || fail "STAGE_CAP must be set for a paid ACTION"
BOOT_H=${BOOT_H:-0.3}; DL_CAP=${DL_CAP:-1}; MIN_CREDIT=${MIN_CREDIT:-0}
now=$(date +%s); JOB_T0=${JOB_T0:-$now}; POST_MIN=${POST_MIN:-50}; FINAL_MIN=${FINAL_MIN:-40}
HARD_BY=$(( JOB_T0 + (${JOB_TIMEOUT_MIN:-360} - POST_MIN) * 60 ))
if [ "$ACTION" = bench ]; then
  need=$(br_need_min)
  hours=${HOURS:-2}; num "$hours" || fail "HOURS=$hours is not a number"
  if ! ge "$hours * 60" "$need"; then echo "HOURS=$hours is shorter than one machine's run ($need min): pricing and using $need min"; hours=$(echo "scale=2; $need / 60 + 0.01" | bc -l); fi
  attempts=${MAX_ATTEMPTS:-3}
  if [ "${INTERRUPTIBLE:-0}" = 1 ]; then hmax=${HOURLY_MAX:-${BID_MAX:-0.15}}; else hmax=${HOURLY_MAX:-${MAX_RATE:-0.40}}; fi
  dlp=${DL_PRICE_MAX:-0.01}; dlg=${DL_GB_PER_H_MAX:-8}
  for v in "$hmax" "$dlp" "$dlg" "$attempts"; do num "$v" || fail "not a number: $v"; done
  dl=$(echo "$n * $attempts * $hours * $dlg * $dlp" | bc -l); ge "$dl" "$DL_CAP" || dl=$DL_CAP
  # one attempt per shard must fit the job: start stagger (20 s per machine) + boot 15 min + run + wrap-up
  fit=$(( now + n * 20 + (15 + need + FINAL_MIN) * 60 ))
else
  hours=${GT_HOURS:-3}; attempts=1; hmax=${MAX_RATE:-0.45}; dl=$DL_CAP; dlp=""; need=0
  for v in "$hours" "$hmax"; do num "$v" || fail "not a number: $v"; done
  fit=$(( now + n * 15 + 225 * 60 ))   # vast_gpu_test.sh: <= 25 min boot + 190 min test + copy-back
fi
gpu=$(echo "$n * $attempts * ($hours + $BOOT_H) * $hmax" | bc -l)
worst=$(echo "$gpu + $dl" | bc -l | xargs printf %.2f)
echo "ACTION=$ACTION worst case \$$worst = $n machines x $attempts attempts x ($hours h guard + $BOOT_H h boot) x \$$hmax/h all-in ($(printf %.2f "$gpu")) + downloads \$$(printf %.2f "$dl")"
ge "$STAGE_CAP" "$worst" || fail "worst case \$$worst above STAGE_CAP \$$STAGE_CAP"
js=$(timeout 60 vastai show user --raw 2>/dev/null) || fail "could not read the account (credit unknown)"
credit=$(echo "$js" | jq -er '(.credit // .balance) | numbers' 2>/dev/null) || fail "credit missing or not a number in the account record"
echo "credit \$$credit; required MIN_CREDIT \$$MIN_CREDIT + worst case \$$worst"
ge "$credit" "$(echo "$MIN_CREDIT + $worst" | bc -l)" || fail "credit \$$credit below MIN_CREDIT + worst case"
[ "$fit" -le "$HARD_BY" ] || fail "one machine's run ($need min + boot + wrap-up) does not fit before the job deadline $(date -u -d "@$HARD_BY" +%TZ)"
{ echo "GATE_PAID=1"; echo "GATE_HOURS=$hours"; echo "GATE_HOURLY_MAX=$hmax"; echo "GATE_DL_PRICE_MAX=$dlp"; echo "GATE_WORST=$worst"
  echo "HARD_BY=$HARD_BY"; echo "FINAL_MIN=$FINAL_MIN"; echo "BR_GATED=1"; } >> "$out"
echo "spend gate passed (job deadline for machines $(date -u -d "@$HARD_BY" +%TZ))"
