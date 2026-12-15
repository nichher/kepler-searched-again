#!/bin/bash
# Runner side of .github/workflows/vultr.yml, ACTION=nasa: rent ONE Vultr CPU VM, run NASA's TPS there
# (scripts/vultr_nasa_vm.sh), bring the results back, ALWAYS destroy the VM. docs/vultr_nasa.md.
# Usage: scripts/vultr_nasa.sh settings|cleanup|create|start|poll|fetch|destroy
# VULTR_API_KEY is read only by the API steps (settings, cleanup, create, destroy). It is sent to
# api.vultr.com on curl's stdin (never on a command line), never printed, never sent to the VM.
# State between steps: $GITHUB_ENV (VM_ID, KEY_ID, VM_IP, ...) and $RUNNER_TEMP.
set -uo pipefail
T=${RUNNER_TEMP:-/tmp}
LABEL=kr-nasa-${GITHUB_RUN_ID:-local}-${GITHUB_RUN_ATTEMPT:-1}   # instance label = ssh key name
TAG=kr-auto
KEYF=$T/kr_vm_key
SSHO=(-i "$KEYF" -o BatchMode=yes -o StrictHostKeyChecking=accept-new -o UserKnownHostsFile="$T/kr_known_hosts"
      -o ConnectTimeout=20 -o ServerAliveInterval=30 -o ServerAliveCountMax=4 -o LogLevel=ERROR)
setenv() { echo "$1=$2" >> "${GITHUB_ENV:-/dev/null}"; export "$1=$2"; }
die() { echo "ERROR: $*" >&2; exit 1; }

# api METHOD PATH [JSON]: body on stdout; HTTP >= 300 -> only Vultr's error text on stderr, return 1.
# Retries on network errors, 429 and 5xx. The response body file is removed (a create reply holds the
# VM's root password, which is never needed: we log in with our own key).
api() {
  local m=$1 p=$2 d=${3:-} code try args
  [ -n "${VULTR_API_KEY:-}" ] || die "VULTR_API_KEY is not set"
  for try in 1 2 3 4 5; do
    args=(-sS --max-time 60 -X "$m" -o "$T/api.body" -w '%{http_code}' -H @-)
    [ -n "$d" ] && args+=(-H 'Content-Type: application/json' --data "$d")
    code=$(printf 'Authorization: Bearer %s\n' "$VULTR_API_KEY" | curl "${args[@]}" "https://api.vultr.com/v2/$p") || code=000
    case "$code" in
      2??) cat "$T/api.body" 2>/dev/null; rm -f "$T/api.body"; return 0;;
      000|429|5??) sleep $(( try * 5 ));;
      *) break;;
    esac
  done
  echo "api $m $p: HTTP $code $(jq -r '.error? // empty' "$T/api.body" 2>/dev/null | head -c 300)" >&2
  rm -f "$T/api.body"; return 1
}
balance() { api GET account | jq -r '"account: balance \(.account.balance) (negative = credit left), pending charges \(.account.pending_charges)"' || true; }
ours() {     # instances of this automation: tag kr-auto and label kr-nasa-*; "id label status created"
  api GET "instances?per_page=500" | jq -r --arg t "$TAG" \
    '.instances[]? | select(((.tags // []) | index($t)) and (.label | startswith("kr-nasa-"))) | "\(.id) \(.label) \(.status) \(.date_created)"'
}
destroy_id() {   # destroy one instance, retrying while it is still being built (locked)
  local id=$1 i
  for i in $(seq 1 15); do
    api DELETE "instances/$id" > /dev/null && { echo "destroyed instance $id"; return 0; }
    api GET "instances/$id" > /dev/null 2>&1 || { echo "instance $id is gone"; return 0; }
    sleep 20
  done
  echo "could not destroy instance $id" >&2; return 1
}
conf() {
  [ -f vultr.conf ] || die "vultr.conf missing"
  source vultr.conf
  PLAN=${PLAN:-voc-g-32c-128gb-640s-amd}; RUN_MIN=${RUN_MIN:-290}; MAX_USD=${MAX_USD:-8}
  [[ "${STAGE:-}" =~ ^[A-Za-z0-9._-]+$ ]] || die "STAGE must be set (letters, digits, . _ -)"
  [[ "${LIST:-}" =~ ^data/[A-Za-z0-9._/-]+$ ]] && [ -f "$LIST" ] || die "LIST must be a file under data/ ($LIST)"
  [[ "$RUN_MIN" =~ ^[0-9]+$ ]] && [ "$RUN_MIN" -ge 10 ] && [ "$RUN_MIN" -le 290 ] \
    || die "RUN_MIN must be 10..290 (the job, with setup, fetch and destroy, must end inside 350 min)"
  [ -z "${NJOBS:-}" ] || [[ "$NJOBS" =~ ^[0-9]+$ ]] || die "NJOBS must be a number"
  [[ "$MAX_USD" =~ ^[0-9]+([.][0-9]+)?$ ]] || die "MAX_USD must be a number"
  [[ "$PLAN" =~ ^[a-z0-9-]+$ ]] || die "bad PLAN"
}

cmd_settings() {
  conf
  local plan price est os region r prefer locs
  setenv JOB_START "$(date +%s)"
  # the VM's search must end by then: setup (<= 30 min) + RUN_MIN, leaving ~25 min for fetch and destroy
  setenv DEADLINE $(( JOB_START + (RUN_MIN + 30) * 60 ))
  setenv STAGE "$STAGE"; setenv LIST "$LIST"; setenv PLAN "$PLAN"; setenv RUN_MIN "$RUN_MIN"; setenv LABEL "$LABEL"
  balance
  plan=$(for t in voc vc2 vhf vhp; do api GET "plans?type=$t&per_page=500"; done | jq -s -c --arg p "$PLAN" '[.[].plans[]? | select(.id == $p)][0] // empty')
  [ -n "$plan" ] || die "plan $PLAN not found"
  price=$(jq -r '(.hourly_cost // (.monthly_cost / 730))' <<< "$plan")
  est=$(awk -v h="$price" -v m="$RUN_MIN" 'BEGIN { printf "%.2f", h * (m + 30) / 60 }')
  echo "plan $PLAN: $(jq -r '"\(.vcpu_count) vCPU, \(.ram) MB RAM"' <<< "$plan"), \$$(printf '%.3f' "$price")/h; RUN_MIN $RUN_MIN -> at most ~\$$est (MAX_USD $MAX_USD)"
  awk -v e="$est" -v m="$MAX_USD" 'BEGIN { exit !(e <= m) }' || die "estimated \$$est is above MAX_USD=$MAX_USD: not starting"
  setenv PRICE "$price"
  os=$(api GET "os?per_page=500" | jq -r '[.os[] | select(.arch == "x64" and (.name | test("^Ubuntu 24\\.04")))][0].id // empty')
  [ -n "$os" ] || die "Ubuntu 24.04 x64 not in Vultr's OS list"
  echo "OS: Ubuntu 24.04 x64 (id $os)"; setenv OS_ID "$os"
  # region: REGION from vultr.conf, else the first of the plan's locations (US east first: the light curves
  # come from STScI's S3 bucket in us-east-1) that reports the plan as available now
  locs=$(jq -r '.locations[]' <<< "$plan")
  prefer="${REGION:-} ewr atl mia ord dfw sjc lax sea $locs"
  region=""
  for r in $prefer; do
    grep -qx "$r" <<< "$locs" || continue
    if api GET "regions/$r/availability" | jq -e --arg p "$PLAN" '.available_plans | index($p)' > /dev/null; then region=$r; break; fi
  done
  [ -n "$region" ] || die "plan $PLAN is not available in any of its regions now ($(echo $locs))"
  echo "region: $region"; setenv REGION "$region"
  echo "list: $LIST ($(grep -c '^[0-9]' "$LIST") stars), stage $STAGE, NJOBS ${NJOBS:-auto}, OCT_TIMEOUT ${OCT_TIMEOUT:-9000}"
  echo "search ends by $(date -u -d "@$DEADLINE" +%FT%TZ) at the latest"
}

cmd_cleanup() {   # leftovers of earlier crashed runs (never this run's)
  local id label rest n=0 key
  while read -r id label rest; do
    [ -n "$id" ] || continue
    [ "$label" = "$LABEL" ] && continue
    echo "leftover instance from an earlier run: $label ($id, $rest)"
    destroy_id "$id" && n=$((n + 1))
  done < <(ours)
  for key in $(api GET "ssh-keys?per_page=500" | jq -r --arg l "$LABEL" '.ssh_keys[]? | select((.name | startswith("kr-nasa-")) and .name != $l) | .id'); do
    api DELETE "ssh-keys/$key" > /dev/null && echo "deleted leftover ssh key $key"
  done
  echo "cleanup: destroyed $n leftover instance(s)"
}

cmd_create() {
  local key body id st ip i
  rm -f "$KEYF" "$KEYF.pub"
  ssh-keygen -q -t ed25519 -N '' -C "$LABEL" -f "$KEYF" || die "ssh-keygen failed"
  key=$(api POST ssh-keys "$(jq -nc --arg n "$LABEL" --arg k "$(cat "$KEYF.pub")" '{name: $n, ssh_key: $k}')" | jq -r '.ssh_key.id // empty')
  [ -n "$key" ] || die "could not register the ssh key"
  setenv KEY_ID "$key"; echo "ssh key $key registered"
  body=$(jq -nc --arg r "$REGION" --arg p "$PLAN" --argjson o "$OS_ID" --arg l "$LABEL" --arg t "$TAG" --arg k "$key" \
    '{region: $r, plan: $p, os_id: $o, label: $l, hostname: $l, tags: [$t], sshkey_id: [$k], backups: "disabled", enable_ipv6: false}')
  id=$(api POST instances "$body" | jq -r '.instance.id // empty')
  [ -n "$id" ] || die "could not create the instance"
  setenv VM_ID "$id"; setenv VM_START "$(date +%s)"
  echo "instance $id ($LABEL) created: $PLAN in $REGION"
  for i in $(seq 1 60); do   # up to 20 min to become active with an address
    read -r st ip < <(api GET "instances/$id" | jq -r '"\(.instance.status)/\(.instance.power_status)/\(.instance.server_status) \(.instance.main_ip)"')
    [ "${st%%/*}" = active ] && [ -n "$ip" ] && [ "$ip" != 0.0.0.0 ] && break
    sleep 20
  done
  [ "${st%%/*}" = active ] && [ "$ip" != 0.0.0.0 ] || die "instance not active after 20 min ($st)"
  setenv VM_IP "$ip"; echo "active: $st, address $ip"
  for i in $(seq 1 40); do   # up to ~15 min for sshd
    ssh "${SSHO[@]}" "root@$ip" true 2> /dev/null && { echo "ssh answers"; return 0; }
    sleep 20
  done
  die "ssh does not answer"
}

cmd_start() {
  [ -n "${VM_IP:-}" ] || die "no VM"
  scp -q "${SSHO[@]}" scripts/vultr_nasa_vm.sh "root@$VM_IP:/root/kr_vm.sh" || die "scp failed"
  ssh "${SSHO[@]}" "root@$VM_IP" "setsid nohup bash /root/kr_vm.sh https://github.com/$GITHUB_REPOSITORY.git $GITHUB_REF_NAME $GITHUB_SHA $DEADLINE > /root/kr_vm.log 2>&1 < /dev/null & sleep 3; cat /root/kr_phase" \
    || die "could not start the run on the VM"
}

cmd_poll() {   # every 60 s until the VM says done; an ssh drop only costs one line
  local stop=$(( DEADLINE + 240 )) line last="" miss=0 n
  n=$(grep -c '^[0-9]' "$LIST")
  while [ "$(date +%s)" -lt "$stop" ]; do
    line=$(ssh "${SSHO[@]}" "root@$VM_IP" "cat /root/kr_phase 2>/dev/null; echo '|'; ls /root/out/*/stars 2>/dev/null | wc -l; echo '|'; head -qn1 /root/out/*/stars/*.txt 2>/dev/null | awk '{ print \$3 }' | sort | uniq -c | tr -s ' \n' ' '; echo '|'; cut -d' ' -f1-3 /proc/loadavg" 2> /dev/null | tr '\n' ' ')
    if [ -z "$line" ]; then miss=$((miss + 1)); echo "$(date -u +%T) no answer over ssh ($miss)"
    else
      miss=0
      IFS='|' read -r ph done_n st load <<< "$line"
      echo "$(date -u +%T) $(echo $ph) | stars done $(echo $done_n)/$n | $(echo $st) | load $(echo $load)"
      case "$ph" in done*) echo "VM finished: $(echo $ph)"; return 0;; esac
      if [ "$ph" != "$last" ]; then
        ssh "${SSHO[@]}" "root@$VM_IP" "tail -n 5 /root/kr_vm.log" 2> /dev/null | sed 's/^/  vm: /'; last=$ph
      fi
    fi
    sleep 60
  done
  echo "WARNING: past the deadline without a done marker; fetching what there is"
}

cmd_fetch() {   # results back in oracle.yml's artifact layout: $RUNNER_TEMP/out/<STAGE>/stars/*.txt
  local O=$T/out/$STAGE el nj np ns nl
  [ -n "${VM_IP:-}" ] || { echo "no VM, nothing to fetch"; return 0; }
  mkdir -p "$O"
  ssh "${SSHO[@]}" "root@$VM_IP" "test -d /root/out && tar -C /root/out --exclude='./*/locks' --exclude='./*/tmp' -czf - ." \
    | tar -xzf - -C "$T/out" || echo "WARNING: result transfer incomplete"
  ssh "${SSHO[@]}" "root@$VM_IP" "cat /root/kr_vm.log; echo == apt; tail -n 30 /root/apt.log; echo == build; tail -n 30 /root/build.log" > "$O/vultr_vm.log" 2> /dev/null || true
  echo "== VM log (tail)"; tail -n 25 "$O/vultr_vm.log"
  [ -d "$O/stars" ] || { echo "no stars directory: the run did not reach the search"; return 0; }
  read -r el nj np < <(awk '/^vultr_run/ { for (i = 1; i < NF; i++) { if ($i == "wall_s") w = $(i+1); if ($i == "njobs") j = $(i+1); if ($i == "nproc") p = $(i+1) } } END { print w + 0, j + 0, p + 0 }' "$O/vultr_run.txt" 2> /dev/null || echo "0 0 0")
  ns=$(ls "$O/stars" | wc -l); nl=$(grep -c '^[0-9]' "$LIST")
  echo "== wall $el s for $ns stars with $nj parallel ($np threads)"
  head -qn1 "$O"/stars/*.txt 2> /dev/null | awk '{ print $3 }' | sort | uniq -c
  head -qn1 "$O"/stars/*.txt 2> /dev/null
  grep -h '^nasatce ' "$O"/stars/*.txt 2> /dev/null || true
  echo "stars/day at this rate: $(( ns * 86400 / (el > 0 ? el : 1) ))"
  echo "not finished (time limit or never started): $(( nl - ns )) of $nl"
}

cmd_destroy() {   # if: always(); destroys by id and by label, deletes the key, then proves nothing is left
  local id rest rc=0 left i
  if [ -n "${VM_ID:-}" ]; then destroy_id "$VM_ID" || rc=1; fi
  while read -r id rest; do   # a create that answered after the step died, or any other copy of this run
    [ -n "$id" ] && [ "$id" != "${VM_ID:-}" ] && { echo "also destroying $id ($rest)"; destroy_id "$id" || rc=1; }
  done < <(ours | awk -v l="$LABEL" '$2 == l')
  for id in $({ echo "${KEY_ID:-}"; api GET "ssh-keys?per_page=500" | jq -r --arg l "$LABEL" '.ssh_keys[]? | select(.name == $l) | .id'; } | sort -u); do
    api DELETE "ssh-keys/$id" > /dev/null && echo "deleted ssh key $id"
  done
  for i in 1 2 3 4 5 6; do   # a destroyed instance can take a moment to leave the list
    sleep 10
    left=$(ours) || { echo "ERROR: could not list instances to check" >&2; exit 1; }
    [ -z "$left" ] && break
  done
  echo "== instances with tag $TAG now:"; [ -n "$left" ] && echo "$left" || echo "(none)"
  if [ -n "${VM_START:-}" ] && [ -n "${PRICE:-}" ]; then
    awk -v s="$VM_START" -v n="$(date +%s)" -v p="$PRICE" 'BEGIN { h = (n - s) / 3600; printf "VM ran %.2f h: about $%.2f\n", h, h * p }'
  fi
  balance
  [ -z "$left" ] || { echo "ERROR: instances with tag $TAG remain: destroy them in the Vultr console" >&2; exit 1; }
  exit $rc
}

case "${1:-}" in
  settings|cleanup|create|start|poll|fetch|destroy) "cmd_$1";;
  *) die "usage: $0 settings|cleanup|create|start|poll|fetch|destroy";;
esac
