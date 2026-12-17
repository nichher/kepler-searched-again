#!/bin/bash
# Runner side of .github/workflows/vultr.yml, ACTION=glow: rent ONE Vultr CPU VM, run the glow search on one
# shard of the star list there (scripts/vultr_glow_vm.sh), bring the results back, ALWAYS destroy the VM.
# Reuses scripts/vultr_nasa.sh (API, create, destroy, leftover checks) with the label prefix kr-glow, so it
# never touches the kr-nasa-* instances of the NASA-path job (and that job's cleanup never touches these).
# Usage: scripts/vultr_glow.sh settings|cleanup|create|start|poll|fetch|destroy. docs/glow_full_run.md.
set -uo pipefail
KR_PREFIX=kr-glow KR_LIB=1 source "$(dirname "$0")/vultr_nasa.sh"

conf() {   # the GLOW_* settings of vultr.conf, mapped onto the names the shared functions use
  [ -f vultr.conf ] || die "vultr.conf missing"
  source vultr.conf
  PLAN=${GLOW_PLAN:-voc-c-32c-64gb-500s-amd}; RUN_MIN=${GLOW_RUN_MIN:-270}; MAX_USD=${GLOW_MAX_USD:-6}
  STAGE=${GLOW_STAGE:-}; LIST=${GLOW_LIST:-}; REGION=${GLOW_REGION:-}; NJOBS=${GLOW_WORKERS:-}
  [[ "$STAGE" =~ ^[A-Za-z0-9._-]+$ ]] || die "GLOW_STAGE must be set (letters, digits, . _ -)"
  [[ "$LIST" =~ ^data/[A-Za-z0-9._/-]+$ ]] && [ -f "$LIST" ] || die "GLOW_LIST must be a file under data/ ($LIST)"
  [[ "${GLOW_START:-}" =~ ^[0-9]+$ ]] && [ "$GLOW_START" -ge 1 ] || die "GLOW_START must be a line number >= 1"
  [[ "${GLOW_COUNT:-}" =~ ^[0-9]+$ ]] && [ "$GLOW_COUNT" -ge 1 ] || die "GLOW_COUNT must be >= 1"
  [[ "$RUN_MIN" =~ ^[0-9]+$ ]] && [ "$RUN_MIN" -ge 10 ] && [ "$RUN_MIN" -le 270 ] \
    || die "GLOW_RUN_MIN must be 10..270 (setup 30 + search + poll/fetch/destroy must end well inside 350 min)"
  [ -z "$NJOBS" ] || [[ "$NJOBS" =~ ^[0-9]+$ ]] || die "GLOW_WORKERS must be a number"
  [ -z "${GLOW_FETCH_THREADS:-}" ] || [[ "$GLOW_FETCH_THREADS" =~ ^[0-9]+$ ]] || die "GLOW_FETCH_THREADS must be a number"
  [[ "$MAX_USD" =~ ^[0-9]+([.][0-9]+)?$ ]] || die "GLOW_MAX_USD must be a number"
  [[ "$PLAN" =~ ^[a-z0-9-]+$ ]] || die "bad GLOW_PLAN"
  [[ "${GLOW_MIN_CREDIT:-30}" =~ ^[0-9]+$ ]] || die "GLOW_MIN_CREDIT must be a number"
}

cmd_glowsettings() {   # settings + credit check: the account's free credit must cover this shard with room left
  local acct credit others
  cmd_settings || exit 1
  # one VM at a time on this account: any instance that is not a kr-glow-* leftover (cleanup removes those)
  # means another job is using the account (e.g. the NASA-path VM): do not start
  others=$(api GET "instances?per_page=500" | jq -r '.instances[]? | select(.label | startswith("kr-glow-") | not) | "\(.label) \(.plan) \(.status)"') \
    || die "could not list instances"
  [ -z "$others" ] || die "other instances are on the account ($(echo $others)): one VM at a time, not starting"
  acct=$(api GET account) || die "could not read the account"
  credit=$(jq -r '(-(.account.balance) - .account.pending_charges)' <<< "$acct")
  awk -v c="$credit" -v p="$PRICE" -v m="$RUN_MIN" -v k="${GLOW_MIN_CREDIT:-30}" 'BEGIN { exit !(c - p * (m + 60) / 60 >= k) }' \
    || die "free credit left (\$$credit) minus this shard's worst case is under \$${GLOW_MIN_CREDIT:-30}: not starting"
  echo "free credit left: \$$credit; shard lines $GLOW_START + $GLOW_COUNT of $LIST"
  setenv GLOW_START "$GLOW_START"; setenv GLOW_COUNT "$GLOW_COUNT"
}

cmd_start() {
  [ -n "${VM_IP:-}" ] || die "no VM"
  scp -q "${SSHO[@]}" scripts/vultr_glow_vm.sh "root@$VM_IP:/root/kr_vm.sh" || die "scp failed"
  ssh "${SSHO[@]}" "root@$VM_IP" "setsid nohup bash /root/kr_vm.sh https://github.com/$GITHUB_REPOSITORY.git $GITHUB_REF_NAME $GITHUB_SHA $DEADLINE > /root/kr_vm.log 2>&1 < /dev/null & sleep 3; cat /root/kr_phase" \
    || die "could not start the run on the VM"
}

cmd_poll() {   # every 60 s until the VM says done; an ssh drop only costs one line
  local stop=$(( DEADLINE + 240 )) line last="" miss=0
  while [ "$(date +%s)" -lt "$stop" ]; do
    line=$(ssh "${SSHO[@]}" "root@$VM_IP" "cat /root/kr_phase 2>/dev/null; echo '|'; cat /root/out/*/status.txt 2>/dev/null | wc -l; echo '|'; tail -n 1 /root/out/*/batch.log 2>/dev/null | cut -c1-160; echo '|'; cut -d' ' -f1-3 /proc/loadavg; df -h /root | awk 'NR == 2 { print \"disk\", \$5 }'" 2> /dev/null | tr '\n' ' ')
    if [ -z "$line" ]; then miss=$((miss + 1)); echo "$(date -u +%T) no answer over ssh ($miss)"
    else
      miss=0
      IFS='|' read -r ph done_n bl load <<< "$line"
      echo "$(date -u +%T) $(echo $ph) | stars done $(echo $done_n)/$GLOW_COUNT | load $(echo $load) | $(echo $bl)"
      case "$ph" in
        "done search-finished"*) echo "VM finished: $(echo $ph)"; return 0;;
        done*) echo "ERROR: VM stopped: $(echo $ph) (results and log are fetched, the VM destroyed)" >&2; exit 1;;
      esac
      if [ "$ph" != "$last" ]; then
        ssh "${SSHO[@]}" "root@$VM_IP" "tail -n 5 /root/kr_vm.log" 2> /dev/null | sed 's/^/  vm: /'; last=$ph
      fi
    fi
    sleep 60
  done
  echo "ERROR: past the deadline without a done marker; fetching what there is" >&2; exit 1
}

cmd_fetch() {   # results back as $RUNNER_TEMP/out/<STAGE>/ (artifact vultr-glow-results)
  local O=$T/out/$STAGE
  [ -n "${VM_IP:-}" ] || { echo "no VM, nothing to fetch"; return 0; }
  mkdir -p "$O"
  ssh "${SSHO[@]}" "root@$VM_IP" "test -d /root/out && tar -C /root/out -czf - ." | tar -xzf - -C "$T/out" \
    || echo "WARNING: result transfer incomplete"
  ssh "${SSHO[@]}" "root@$VM_IP" "cat /root/kr_vm.log; echo == apt; tail -n 30 /root/apt.log" > "$O/vultr_vm.log" 2> /dev/null || true
  echo "== VM log (tail)"; tail -n 25 "$O/vultr_vm.log"
  [ -f "$O/status.txt" ] || { echo "ERROR: no status.txt: the run did not reach the search" >&2; exit 1; }
  echo "== stars by status"; awk '{ s = $2; sub(/:.*/, "", s); n[s]++ } END { for (k in n) print n[k], k }' "$O/status.txt"
  echo "== candidate rows: $(( $(wc -l < "$O/candidates.csv") - 1 )), passing: $(tr -d '\r' < "$O/candidates.csv" | awk -F, 'NR == 1 { for (i = 1; i <= NF; i++) if ($i == "pass") c = i; next } $c == 1' | wc -l)"
  cat "$O/batch_summary.json" 2> /dev/null; echo
  gzip -f "$O/candidates.csv"
}

case "${1:-}" in
  settings) cmd_glowsettings;;
  cleanup|create|start|poll|fetch|destroy) "cmd_$1";;
  *) die "usage: $0 settings|cleanup|create|start|poll|fetch|destroy";;
esac
