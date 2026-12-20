#!/bin/bash
# Runner side of .github/workflows/kbonus-vultr.yml, ACTION=prof: rent ONE Vultr GPU VM (A40 first: same GA102 chip
# as the RTX 3090; A16 if the A40 is refused, e.g. by the account's monthly fee limit), profile the fold kernels with
# Nsight Compute there (scripts/vultr_gpu_prof_vm.sh), bring the reports back, ALWAYS destroy the VM and its key.
# Adapted from scripts/vultr_nasa.sh (same key handling: curl stdin only, never printed, never sent to the VM).
# Usage: scripts/vultr_gpu_prof.sh settings|cleanup|create|start|poll|fetch|destroy
set -uo pipefail
T=${RUNNER_TEMP:-/tmp}
LABEL=kr-gpuprobe-${GITHUB_RUN_ID:-local}-${GITHUB_RUN_ATTEMPT:-1}   # instance label = ssh key name; scheduled reaper covers kr-gpuprobe-*
TAG=kr-auto
KEYF=$T/kr_vm_key
SSHO=(-i "$KEYF" -o BatchMode=yes -o StrictHostKeyChecking=accept-new -o UserKnownHostsFile="$T/kr_known_hosts"
      -o ConnectTimeout=20 -o ServerAliveInterval=30 -o ServerAliveCountMax=4 -o LogLevel=ERROR)
setenv() { echo "$1=$2" >> "${GITHUB_ENV:-/dev/null}"; export "$1=$2"; }
# the key stays a shell variable: not exported to curl, jq, ssh or anything else this script starts
export -n VULTR_API_KEY 2>/dev/null || true
die() { echo "ERROR: $*" >&2; exit 1; }

# api METHOD PATH [JSON]: body on stdout; HTTP >= 300 -> only Vultr's error text on stderr, return 1;
# the last HTTP code is in $T/api.code (000 = no answer). The response body file is removed (a create
# reply holds the VM's root password, which is never needed: we log in with our own key).
# Retries: GET and DELETE on network errors, 429 and 5xx; POST only on 429, because a POST whose answer
# was lost may have created something (callers then look it up by label instead of posting again).
# API_TRIES / API_MAX_TIME shorten this in the destroy step, which runs against a deadline.
api() {
  local m=$1 p=$2 d=${3:-} code try args
  [ -n "${VULTR_API_KEY:-}" ] || die "VULTR_API_KEY is not set"
  for try in $(seq 1 "${API_TRIES:-5}"); do
    args=(-sS --max-time "${API_MAX_TIME:-60}" -X "$m" -o "$T/api.body" -w '%{http_code}' -H @-)
    [ -n "$d" ] && args+=(-H 'Content-Type: application/json' --data "$d")
    code=$(printf 'Authorization: Bearer %s\n' "$VULTR_API_KEY" | curl "${args[@]}" "https://api.vultr.com/v2/$p") || code=000
    echo "$code" > "$T/api.code"
    case "$code" in
      2??) cat "$T/api.body" 2>/dev/null; rm -f "$T/api.body"; return 0;;
      429) sleep $(( try * 5 ));;
      000|5??) [ "$m" = POST ] && break; sleep $(( try * 5 ));;
      *) break;;
    esac
  done
  echo "api $m $p: HTTP $code $(jq -r '.error? // empty' "$T/api.body" 2>/dev/null | head -c 300)" >&2
  rm -f "$T/api.body"; return 1
}
lastcode() { cat "$T/api.code" 2>/dev/null || echo 000; }
balance() { api GET account | jq -r '"account: balance \(.account.balance) (negative = credit left), pending charges \(.account.pending_charges)"' || true; }
ours() {     # instances of this automation: tag kr-auto and label kr-gpuprobe-*; "id label status created"
  api GET "instances?per_page=500" | jq -r --arg t "$TAG" \
    '.instances[]? | select(((.tags // []) | index($t)) and (.label | startswith("kr-gpuprobe-"))) | "\(.id) \(.label) \(.status) \(.date_created)"'
}
destroy_id() {   # destroy one instance, retrying while it is still being built (locked)
  local id=$1 i
  for i in $(seq 1 15); do
    api DELETE "instances/$id" > /dev/null && { echo "destroyed instance $id"; return 0; }
    if ! api GET "instances/$id" > /dev/null 2>&1 && [ "$(lastcode)" = 404 ]; then echo "instance $id is gone"; return 0; fi
    sleep 20
  done
  echo "could not destroy instance $id" >&2; return 1
}
conf() {
  [ -f kbonus-vultr.conf ] && source kbonus-vultr.conf
  PLANS=${PLANS:-"vcg-a40-24c-120g-48vram vcg-a16-6c-60g-16vram"}; VM_MIN=${VM_MIN:-60}; MAX_USD=${MAX_USD:-4}
  [[ "$VM_MIN" =~ ^[0-9]+$ ]] && [ "$VM_MIN" -ge 20 ] && [ "$VM_MIN" -le 120 ] || die "VM_MIN must be 20..120"
  [[ "$MAX_USD" =~ ^[0-9]+([.][0-9]+)?$ ]] || die "MAX_USD must be a number"
  for p in $PLANS; do [[ "$p" =~ ^[a-z0-9-]+$ ]] || die "bad plan $p"; done
}

cmd_settings() {   # every (plan, region) in stock now, in PLANS order, with its price; all must fit MAX_USD
  conf
  local p price est r os n=0
  setenv JOB_START "$(date +%s)"; setenv LABEL "$LABEL"; setenv VM_MIN "$VM_MIN"
  balance
  api GET "plans?type=all&per_page=500" > "$T/plans.json" || die "plan list failed"
  : > "$T/candidates.keep"
  for p in $PLANS; do
    price=$(jq -r --arg p "$p" '[.plans[] | select(.id == $p)][0] | if (.hourly_cost // 0) > 0 then .hourly_cost elif (.monthly_cost // 0) > 0 then .monthly_cost / 730 else empty end' "$T/plans.json")
    [ -n "$price" ] || { echo "plan $p: not listed"; continue; }
    est=$(awk -v h="$price" -v m="$VM_MIN" 'BEGIN { printf "%.2f", h * (m + 15) / 60 }')
    awk -v e="$est" -v m="$MAX_USD" 'BEGIN { exit !(e <= m) }' || { echo "plan $p: ~\$$est above MAX_USD=$MAX_USD, skipped"; continue; }
    for r in $(jq -r --arg p "$p" '[.plans[] | select(.id == $p)][0].locations[]' "$T/plans.json"); do
      api GET "regions/$r/availability" | jq -e --arg p "$p" '.available_plans | index($p)' > /dev/null 2>&1 || continue
      echo "$p $r $price" >> "$T/candidates.keep"; n=$((n + 1))
      echo "in stock: $p in $r at \$$(printf '%.3f' "$price")/h (VM_MIN $VM_MIN -> at most ~\$$est)"
    done
  done
  [ "$n" -gt 0 ] || die "none of PLANS ($PLANS) is in stock within MAX_USD"
  os=$(api GET "os?per_page=500" | jq -r '[.os[] | select(.arch == "x64" and (.name | test("^Ubuntu 24\\.04")))][0].id // empty')
  [ -n "$os" ] || die "Ubuntu 24.04 x64 not in Vultr's OS list"
  echo "OS: Ubuntu 24.04 x64 (id $os)"; setenv OS_ID "$os"
}

cmd_cleanup() {   # leftovers of earlier crashed runs of this job (never this run's)
  local id label rest n=0 bad=0 key
  while read -r id label rest; do
    [ -n "$id" ] || continue
    [ "$id" = LISTFAIL ] && die "could not list instances: not creating a VM without checking for leftovers"
    [ "$label" = "$LABEL" ] && continue
    echo "leftover instance from an earlier run: $label ($id, $rest)"
    destroy_id "$id" && n=$((n + 1)) || bad=$((bad + 1))
  done < <(ours || echo "LISTFAIL")
  for key in $(api GET "ssh-keys?per_page=500" | jq -r --arg l "$LABEL" '.ssh_keys[]? | select((.name | startswith("kr-gpuprobe-")) and .name != $l) | .id'); do
    api DELETE "ssh-keys/$key" > /dev/null && echo "deleted leftover ssh key $key"
  done
  echo "cleanup: destroyed $n leftover instance(s)"
  [ "$bad" = 0 ] || die "$bad leftover instance(s) could not be destroyed: not creating another VM"
}

cmd_create() {   # try each in-stock (plan, region) in order until one is accepted
  local key body id st ip i ids="" p r price
  rm -f "$KEYF" "$KEYF.pub"
  ssh-keygen -q -t ed25519 -N '' -C "$LABEL" -f "$KEYF" || die "ssh-keygen failed"
  key=$(api POST ssh-keys "$(jq -nc --arg n "$LABEL" --arg k "$(cat "$KEYF.pub")" '{name: $n, ssh_key: $k}')" | jq -r '.ssh_key.id // empty')
  if [ -z "$key" ]; then
    sleep 10; key=$(api GET "ssh-keys?per_page=500" | jq -r --arg l "$LABEL" '[.ssh_keys[]? | select(.name == $l) | .id] | if length == 1 then .[0] else empty end')
  fi
  [ -n "$key" ] || die "could not register the ssh key"
  setenv KEY_ID "$key"; echo "ssh key $key registered"
  id=""
  while read -r p r price; do
    body=$(jq -nc --arg r "$r" --arg p "$p" --argjson o "$OS_ID" --arg l "$LABEL" --arg t "$TAG" --arg k "$key" \
      '{region: $r, plan: $p, os_id: $o, label: $l, hostname: $l, tags: [$t], sshkey_id: [$k], backups: "disabled", enable_ipv6: false}')
    echo "create: $p in $r"
    id=$(api POST instances "$body" | jq -r '.instance.id // empty')
    if [ -z "$id" ] && [[ "$(lastcode)" != 4* ]]; then   # no answer or 5xx: it may exist; never POST twice
      for i in 1 2 3 4 5 6; do sleep 20; ids=$(ours | awk -v l="$LABEL" '$2 == l { print $1 }'); [ -n "$ids" ] && break; done
      [ "$(echo "$ids" | grep -c .)" -le 1 ] || die "more than one instance labelled $LABEL (destroy step removes all)"
      id=$ids; [ -n "$id" ] && echo "create answer was lost; adopted instance $id by its label"
    fi
    [ -n "$id" ] && { setenv PLAN "$p"; setenv REGION "$r"; setenv PRICE "$price"; break; }
    echo "  refused (HTTP $(lastcode)); trying the next option"
  done < "$T/candidates.keep"
  [ -n "$id" ] || die "every option was refused (see Vultr's answers above)"
  setenv VM_ID "$id"; setenv VM_START "$(date +%s)"; setenv DEADLINE $(( $(date +%s) + VM_MIN * 60 ))
  echo "instance $id ($LABEL) created: $PLAN in $REGION, \$$(printf '%.3f' "$PRICE")/h"
  for i in $(seq 1 60); do
    read -r st ip < <(api GET "instances/$id" | jq -r '"\(.instance.status)/\(.instance.power_status)/\(.instance.server_status) \(.instance.main_ip)"')
    [ "${st%%/*}" = active ] && [ -n "$ip" ] && [ "$ip" != 0.0.0.0 ] && break
    sleep 20
  done
  [ "${st%%/*}" = active ] && [ "$ip" != 0.0.0.0 ] || die "instance not active after 20 min ($st)"
  setenv VM_IP "$ip"; echo "active: $st, address $ip"
  for i in $(seq 1 40); do
    ssh "${SSHO[@]}" "root@$ip" true 2> /dev/null && { echo "ssh answers"; return 0; }
    sleep 20
  done
  die "ssh does not answer"
}

cmd_start() {
  [ -n "${VM_IP:-}" ] || die "no VM"
  git archive --format=tar -o "$T/src.tar" HEAD && gzip -nf "$T/src.tar" || die "archive failed"
  ssh "${SSHO[@]}" "root@$VM_IP" 'mkdir -p /root/kr' && scp -q "${SSHO[@]}" "$T/src.tar.gz" "root@$VM_IP:/root/kr/src.tgz" \
    && scp -q "${SSHO[@]}" scripts/vultr_gpu_prof_vm.sh "root@$VM_IP:/root/kr_vm.sh" || die "upload failed"
  ssh "${SSHO[@]}" "root@$VM_IP" "setsid nohup bash /root/kr_vm.sh $DEADLINE > /root/kr_vm.log 2>&1 < /dev/null & sleep 3; cat /root/kr_phase" \
    || die "could not start the run on the VM"
}

cmd_poll() {
  local stop=$(( DEADLINE + 120 )) ph last="" miss=0
  while [ "$(date +%s)" -lt "$stop" ]; do
    ph=$(timeout 60 ssh "${SSHO[@]}" "root@$VM_IP" "cat /root/kr_phase 2>/dev/null" 2> /dev/null)
    if [ -z "$ph" ]; then miss=$((miss + 1)); echo "$(date -u +%T) no answer over ssh ($miss)"; [ "$miss" -ge 10 ] && break
    else
      miss=0
      [ "$ph" != "$last" ] && { echo "$(date -u +%T) phase: $ph"; timeout 60 ssh "${SSHO[@]}" "root@$VM_IP" "tail -n 6 /root/kr_vm.log" 2> /dev/null | sed 's/^/  vm: /'; last=$ph; }
      case "$ph" in done*) echo "VM finished: $ph"; return 0;; esac
    fi
    sleep 30
  done
  echo "ERROR: no done marker by the deadline; fetching what there is" >&2; exit 1
}

cmd_fetch() {
  local O=$T/out
  [ -n "${VM_IP:-}" ] || { echo "no VM, nothing to fetch"; return 0; }
  mkdir -p "$O"
  timeout 600 ssh "${SSHO[@]}" "root@$VM_IP" "tar -C /root -czf - prof kr_vm.log apt.log kr_phase 2>/dev/null" | tar -xzf - -C "$O" \
    || echo "WARNING: transfer incomplete"
  echo "plan ${PLAN:-?} region ${REGION:-?} price ${PRICE:-?}/h" > "$O/vm.txt"
  echo "== VM log (tail)"; tail -n 40 "$O/kr_vm.log" 2> /dev/null
  echo "== timing"; cat "$O/prof/timing.txt" 2> /dev/null
  echo "== counters probe"; head -20 "$O/prof/ncu_probe.txt" 2> /dev/null
  echo "== ncu summary"; head -60 "$O/prof/ncu_summary.txt" 2> /dev/null
}

cmd_destroy() {
  local id rest rc=0 left i
  API_TRIES=3 API_MAX_TIME=20
  rm -f "$KEYF" "$KEYF.pub" "$T/kr_known_hosts"
  if [ -n "${VM_ID:-}" ]; then destroy_id "$VM_ID" || rc=1; fi
  while read -r id rest; do
    [ -n "$id" ] && [ "$id" != "${VM_ID:-}" ] && { echo "also destroying $id ($rest)"; destroy_id "$id" || rc=1; }
  done < <(ours | awk -v l="$LABEL" '$2 == l')
  for id in $({ echo "${KEY_ID:-}"; api GET "ssh-keys?per_page=500" | jq -r --arg l "$LABEL" '.ssh_keys[]? | select(.name == $l) | .id'; } | sort -u); do
    api DELETE "ssh-keys/$id" > /dev/null && echo "deleted ssh key $id"
  done
  for i in 1 2 3 4 5 6; do
    sleep 10
    left=$(ours | awk -v l="$LABEL" '$2 == l') || { echo "ERROR: could not list instances to check" >&2; exit 1; }
    [ -z "$left" ] && break
  done
  echo "== this run's instances now:"; [ -n "$left" ] && echo "$left" || echo "(none)"
  if [ -n "${VM_START:-}" ] && [ -n "${PRICE:-}" ]; then
    awk -v s="$VM_START" -v n="$(date +%s)" -v p="$PRICE" 'BEGIN { h = (n - s) / 3600; printf "VM ran %.2f h: about $%.2f\n", h, h * p }'
  fi
  balance
  [ -z "$left" ] || { echo "ERROR: instance $LABEL remains: destroy it in the Vultr console (the reaper also will)" >&2; exit 1; }
  exit $rc
}

case "${1:-}" in
  settings|cleanup|create|start|poll|fetch|destroy) "cmd_$1";;
  *) die "usage: $0 settings|cleanup|create|start|poll|fetch|destroy";;
esac
