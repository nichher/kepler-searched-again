#!/bin/bash
# Runner side of .github/workflows/vultr-cal.yml (branch vultr-cal, settings in vultr-cal.conf). Copy of scripts/vultr_cmb.sh for the third
# machine slot: other label, tag, settings file and result folder, nothing else changed.
#   info     read-only: account credit, GPU plans (price, vCPU, RAM, GPU, regions in stock), many-core CPU plans
#   settings bench: spend gate + the in-stock (plan, region) options, in PLANS order
#   create   bench: ONE GPU VM (label vultr<run id>-<attempt>), fresh ssh key; starts the 75-min watchdog
#   start / poll / fetch   the combined pass (scripts/pilot_pod_run.sh PIPELINE=combined, as on Vast) on the VM
#   destroy  bench: destroy this run's VM and key, prove none is left
#   check    independent: list every instance labelled vultr<run id>-*, destroy any, fail loudly if one remains
#   watchdog VM_ID AT  (background, started by create): destroy VM_ID at epoch AT whatever happens
# Adapted from scripts/vultr_gpu_prof.sh. The API key goes to api.vultr.com on curl's stdin only: never on a
# command line, never printed, never sent to the VM. Only instances labelled vultr<this run id>-* are ever destroyed.
set -uo pipefail
T=${RUNNER_TEMP:-/tmp}
PREFIX=vultrcal${GITHUB_RUN_ID:-local}-   # slot 2: other label than slot 1 (vultr<run id>-); never a prefix of it or the reverse
LABEL=${PREFIX}${GITHUB_RUN_ATTEMPT:-1}${SHARD_I:+-s$SHARD_I}   # stage: one VM per shard
TAG=kr-vultrcal
KEYF=$T/kr_vm_key
SSHO=(-i "$KEYF" -o BatchMode=yes -o StrictHostKeyChecking=accept-new -o UserKnownHostsFile="$T/kr_known_hosts"
      -o ConnectTimeout=20 -o ServerAliveInterval=30 -o ServerAliveCountMax=4 -o LogLevel=ERROR)
setenv() { echo "$1=$2" >> "${GITHUB_ENV:-/dev/null}"; export "$1=$2"; }
export -n VULTR_API_KEY 2>/dev/null || true
die() { echo "ERROR: $*" >&2; exit 1; }
needkey() { [ -n "${VULTR_API_KEY:-}" ] || die "the GitHub secret VULTR_API_KEY is missing or empty in this repository: nothing was called"; }
case "${1:-}" in start|poll|fetch) ;; *) needkey;; esac   # VM-side steps (ssh only) get no key

api() {   # api METHOD PATH [JSON] -> body on stdout; failure: HTTP code + Vultr's error on stderr, return 1
  local m=$1 p=$2 d=${3:-} code try args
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
# Vultr shows credit as a negative balance; pending charges are this month's unbilled usage, paid from that credit.
credit() { api GET account | jq -r '.account | "\(.balance) \(.pending_charges)"'; }
credit_left() { read -r b p < <(credit) || return 1; awk -v b="$b" -v p="$p" 'BEGIN { printf "%.2f", -b - p }'; }
mine() {   # instances of THIS run (label vultr<run id>-*): "id label status created"; non-zero if the list cannot be read
  local js; js=$(api GET "instances?per_page=500") || return 1
  echo "$js" | jq -r --arg p "$PREFIX" '.instances[]? | select(.label | startswith($p)) | "\(.id) \(.label) \(.status) \(.date_created)"'
}
destroy_id() {
  local id=$1 i
  for i in $(seq 1 15); do
    api DELETE "instances/$id" > /dev/null && { echo "destroyed instance $id"; return 0; }
    if ! api GET "instances/$id" > /dev/null 2>&1 && [ "$(lastcode)" = 404 ]; then echo "instance $id is gone"; return 0; fi
    sleep 20
  done
  echo "could not destroy instance $id" >&2; return 1
}
conf() {
  [ -f vultr-cal.conf ] && source vultr-cal.conf
  ACTION=${ACTION:-info}; PLANS=${PLANS:-"vcg-a40-24c-120g-48vram vcg-a100-12c-120g-80vram vcg-a16-12c-120g-32vram vcg-a16-6c-60g-16vram"}
  WATCHDOG_MIN=${WATCHDOG_MIN:-75}; SEARCH_MIN=${SEARCH_MIN:-60}; MAX_USD=${MAX_USD:-5}; MIN_CREDIT_AFTER=${MIN_CREDIT_AFTER:-20}
  if [ "$ACTION" = stage ]; then   # production stage: MACHINES VMs (one per shard), total worst case <= STAGE_CAP
    MACHINES=${MACHINES:-1}; STAGE_CAP=${STAGE_CAP:-0}; MIN_CREDIT_AFTER=${MIN_CREDIT_AFTER:-10}
    [[ "$MACHINES" =~ ^[0-9]+$ ]] && [ "$MACHINES" -ge 1 ] && [ "$MACHINES" -le 12 ] || die "MACHINES must be 1..12"
    [[ "$WATCHDOG_MIN" =~ ^[0-9]+$ ]] && [ "$WATCHDOG_MIN" -ge 30 ] && [ "$WATCHDOG_MIN" -le 320 ] || die "WATCHDOG_MIN must be 30..320"
    [[ "$SEARCH_MIN" =~ ^[0-9]+$ ]] && [ "$SEARCH_MIN" -le $((WATCHDOG_MIN - 20)) ] || die "SEARCH_MIN must be <= WATCHDOG_MIN - 20"
    awk -v m="$STAGE_CAP" 'BEGIN { exit !(m > 0 && m <= 120) }' || die "STAGE_CAP must be in (0, 120]"
    awk -v k="$MIN_CREDIT_AFTER" 'BEGIN { exit !(k >= 10) }' || die "MIN_CREDIT_AFTER must be >= 10 (never bill the card)"
    MAX_USD=$(awk -v c="$STAGE_CAP" -v n="$MACHINES" 'BEGIN { printf "%.4f", c / n }')   # per machine
  else
    [[ "$WATCHDOG_MIN" =~ ^[0-9]+$ ]] && [ "$WATCHDOG_MIN" -ge 30 ] && [ "$WATCHDOG_MIN" -le 75 ] || die "WATCHDOG_MIN must be 30..75"
    [[ "$SEARCH_MIN" =~ ^[0-9]+$ ]] && [ "$SEARCH_MIN" -le 60 ] && [ "$SEARCH_MIN" -lt "$WATCHDOG_MIN" ] || die "SEARCH_MIN must be <= 60 and < WATCHDOG_MIN"
    awk -v m="$MAX_USD" 'BEGIN { exit !(m > 0 && m <= 5) }' || die "MAX_USD must be in (0, 5]"
  fi
  for p in $PLANS; do [[ "$p" =~ ^[a-z0-9-]+$ ]] || die "bad plan $p"; done
}
price_of() { jq -r --arg p "$1" '[.plans[] | select(.id == $p)][0] | if (.hourly_cost // 0) > 0 then .hourly_cost elif (.monthly_cost // 0) > 0 then .monthly_cost / 730 else empty end' "$T/plans.json"; }

cmd_info() {
  local r a
  echo "== secret VULTR_API_KEY: present (value never printed)"
  echo "== account (Vultr: a NEGATIVE balance is credit; pending charges = this month's usage not yet invoiced)"
  api GET account > "$T/acct.json" || die "account read failed (is the key valid / allowed from GitHub's IPs?)"
  jq -r '.account | "balance \(.balance)  pending_charges \(.pending_charges)  last_payment_date \(.last_payment_date // "-")  last_payment_amount \(.last_payment_amount // "-")"' "$T/acct.json"
  jq -r '.account | if .balance < 0 then "credit remaining after pending charges: $\(-.balance - .pending_charges | . * 100 | round / 100)" else "NO CREDIT: balance \(.balance) >= 0 (any spend is real money)" end' "$T/acct.json"
  echo "== billing history (latest 25: date, type, description, amount, balance; read-only)"
  api GET "billing/history?per_page=25" | jq -r '.billing_history[]? | "\(.date)  \(.type)  \(.description)  amount \(.amount)  balance \(.balance)"' || echo "(billing history not readable)"
  echo "== instances on the account now (all count toward Vultr's monthly fee limit at their monthly price)"
  api GET "plans?type=all&per_page=500" > "$T/plans.json" || die "plan list failed"
  api GET "instances?per_page=500" | jq -r '.instances[]? | "\(.label) \(.plan) \(.status) \(.region)"' | while read -r l p st r; do
    echo "$l $p $st $r monthly \$$(jq -r --arg p "$p" '[.plans[] | select(.id == $p)][0].monthly_cost // "?"' "$T/plans.json")"; done
  echo "(end of instance list)"
  echo "== bare metal machines on the account now"
  api GET "bare-metals?per_page=500" | jq -r '"count \(.bare_metals | length)", (.bare_metals[]? | "\(.label) \(.plan) \(.status) \(.region) \(.date_created)")' || echo "(bare metal list not readable)"
  echo "== instance count (all cities)"; api GET "instances?per_page=500" | jq -r '"count \(.instances | length)  total \(.meta.total // "-")"'
  echo "== regions: which GPU (vcg-*) and big CPU plans are in stock now"
  : > "$T/instock.txt"
  for r in $(api GET "regions?per_page=500" | jq -r '.regions[].id'); do
    api GET "regions/$r/availability" 2>/dev/null | jq -r --arg r "$r" '.available_plans // [] | .[] | "\(.) \($r)"' >> "$T/instock.txt"
  done
  echo "== GPU plans (type vcg/vdm or vcg-*): \$/h, vCPU, RAM GB, GPU, VRAM, monthly (counts toward the fee limit), in stock in"
  jq -r '.plans[] | select((.id | startswith("vcg-")) or .type == "vcg") | [.id, ((if (.hourly_cost // 0) > 0 then .hourly_cost else .monthly_cost / 730 end) * 1000 | round / 1000), .vcpu_count, (.ram / 1024 | floor), (.gpu_type // "-"), (.gpu_vram_gb // "-"), .monthly_cost] | @tsv' "$T/plans.json" \
    | sort -t$'\t' -k2,2n | while IFS=$'\t' read -r id h v ram g vr mo; do
      echo "$id  \$$h/h  ${v} vCPU  ${ram} GB  $g ${vr}GB  monthly \$$mo  in stock: $(awk -v p="$id" '$1 == p { printf "%s ", $2 }' "$T/instock.txt")"; done
  echo "== CPU plans with >= 16 vCPU, cheapest per vCPU-hour (20), with regions in stock"
  jq -r '.plans[] | select((.id | startswith("vcg-") | not) and .vcpu_count >= 16) | [.id, ((if (.hourly_cost // 0) > 0 then .hourly_cost else .monthly_cost / 730 end)), .vcpu_count, (.ram / 1024 | floor), .type] | @tsv' "$T/plans.json" \
    | awk -F'\t' '{ printf "%s\t%.4f\t%.3f\t%s\t%s\t%s\n", $1, $2 / $3, $2, $3, $4, $5 }' | sort -t$'\t' -k2,2n | head -20 \
    | while IFS=$'\t' read -r id pc h v ram ty; do
      echo "$id ($ty)  \$$h/h  ${v} vCPU  ${ram} GB  (\$$pc/vCPU-h)  in stock: $(awk -v p="$id" '$1 == p { printf "%s ", $2 }' "$T/instock.txt" | cut -c1-80)"; done
  echo "== bare metal (cheapest 6)"
  api GET "plans-metal?per_page=500" | jq -r '[.plans_metal[]? | {id, cpu_threads, ram, gpu: (.gpu_type // "-"), hourly: (.monthly_cost / 730)}] | sort_by(.hourly) | .[:6][] | "\(.id)  threads \(.cpu_threads)  ram \(.ram)  gpu \(.gpu)  $\(.hourly | . * 1000 | round / 1000)/h"' || true
  echo "NOTE: the API does not say whether promotional credit covers GPU plans; the bench gate assumes usage is paid from the credit and keeps a hard cap."
}

cmd_settings() {   # spend gate: every option must fit MAX_USD at WATCHDOG_MIN rounded UP to whole hours, and leave credit
  conf
  local p price est r os n=0 left hrs
  setenv LABEL "$LABEL"
  [ "$ACTION" = bench ] || [ "$ACTION" = stage ] || die "settings is for ACTION=bench or stage"
  left=$(credit_left) || die "could not read the account"
  echo "credit remaining after pending charges: \$$left"
  hrs=$(( (WATCHDOG_MIN + 59) / 60 ))   # Vultr may bill a started hour in full: price the watchdog time rounded up
  api GET "plans?type=all&per_page=500" > "$T/plans.json" || die "plan list failed"
  : > "$T/candidates.keep"
  for p in $PLANS; do
    price=$(price_of "$p"); [ -n "$price" ] || { echo "plan $p: not listed"; continue; }
    est=$(awk -v h="$price" -v n="$hrs" 'BEGIN { printf "%.2f", h * n }')
    awk -v e="$est" -v m="$MAX_USD" 'BEGIN { exit !(e <= m) }' || { echo "plan $p: \$$price/h x $hrs h = \$$est > MAX_USD $MAX_USD: refused"; continue; }
    [ "$ACTION" = stage ] || awk -v l="$left" -v e="$est" -v k="$MIN_CREDIT_AFTER" 'BEGIN { exit !(l - e >= k) }' || { echo "plan $p: credit \$$left - \$$est < \$$MIN_CREDIT_AFTER: refused (would risk real money)"; continue; }
    for r in $(jq -r --arg p "$p" '[.plans[] | select(.id == $p)][0].locations[]' "$T/plans.json"); do
      api GET "regions/$r/availability" | jq -e --arg p "$p" '.available_plans | index($p)' > /dev/null 2>&1 || continue
      echo "$p $r $price" >> "$T/candidates.keep"; n=$((n + 1))
      echo "gate ok: $p in $r at \$$(printf '%.3f' "$price")/h; worst case \$$est (watchdog $WATCHDOG_MIN min, billed as $hrs h)"
    done
  done
  [ "$n" -gt 0 ] || die "spend gate: no option in stock within MAX_USD=$MAX_USD and the credit: nothing rented"
  os=$(api GET "os?per_page=500" | jq -r --arg v "${OS_VER:-24.04}" '[.os[] | select(.arch == "x64" and (.name | startswith("Ubuntu " + $v)))][0].id // empty')
  [ -n "$os" ] || die "Ubuntu ${OS_VER:-24.04} x64 not in Vultr's OS list"
  echo "OS: Ubuntu ${OS_VER:-24.04} x64 (id $os)"; setenv OS_ID "$os"
  # REGIONS (optional): preferred regions first, others after
  if [ -n "${REGIONS:-}" ]; then { for r in $REGIONS; do awk -v r="$r" '$2 == r' "$T/candidates.keep"; done
      [ "${REGIONS_ONLY:-0}" = 1 ] || awk -v rs=" $REGIONS " 'index(rs, " " $2 " ") == 0' "$T/candidates.keep"; } > "$T/c2" && mv "$T/c2" "$T/candidates.keep"; fi
  # REGIONS_ONLY: if none of REGIONS has the plan in stock, wait for stock (STOCK_WAIT_MIN; 0 = no wait) instead of
  # renting elsewhere: A16 VMs in ewr (twice) and sjc (vultrs3 run 50610250789) never answered ssh; ord always did
  if [ "${REGIONS_ONLY:-0}" = 1 ] && [ ! -s "$T/candidates.keep" ]; then
    local t0; t0=$(date +%s)
    while [ ! -s "$T/candidates.keep" ] && [ $(( $(date +%s) - t0 )) -lt $(( ${STOCK_WAIT_MIN:-0} * 60 )) ]; do
      echo "$(date -u +%T)Z none of REGIONS ($REGIONS) has ${PLANS} in stock; checking again in 2 min"; sleep 120
      for p in $PLANS; do price=$(price_of "$p"); [ -n "$price" ] || continue
        for r in $REGIONS; do api GET "regions/$r/availability" | jq -e --arg p "$p" '.available_plans | index($p)' > /dev/null 2>&1 &&
          echo "$p $r $price" >> "$T/candidates.keep" || true; done; done
    done
    [ -s "$T/candidates.keep" ] || die "NO STOCK: ${PLANS} not in stock in REGIONS ($REGIONS) after ${STOCK_WAIT_MIN:-0} min: nothing rented"
  fi
  echo "order:"; sed 's/^/  /' "$T/candidates.keep" | head -5
  setenv WATCHDOG_MIN "$WATCHDOG_MIN"; setenv SEARCH_MIN "$SEARCH_MIN"; setenv CREDIT_BEFORE "$left"
  echo "instances already labelled ${PREFIX}* (should be none):"; mine || die "could not list instances"
}

cmd_gate() {   # stage: the WHOLE stage's worst case (MACHINES x dearest plan x watchdog hours rounded up) vs cap and credit
  conf
  [ "$ACTION" = stage ] || { echo "ACTION=$ACTION: no stage gate"; return 0; }
  local left hrs pmax worst
  left=$(credit_left) || die "could not read the account"
  hrs=$(( (WATCHDOG_MIN + 59) / 60 ))
  api GET "plans?type=all&per_page=500" > "$T/plans.json" || die "plan list failed"
  pmax=$(for p in $PLANS; do price_of "$p"; done | sort -g | tail -1); [ -n "$pmax" ] || die "no plan of PLANS is listed"
  worst=$(awk -v n="$MACHINES" -v p="$pmax" -v h="$hrs" 'BEGIN { printf "%.2f", n * p * h }')
  echo "stage gate: $MACHINES machines x \$$pmax/h x $hrs h = \$$worst worst case; STAGE_CAP \$$STAGE_CAP; credit left \$$left; keep >= \$$MIN_CREDIT_AFTER"
  awk -v w="$worst" -v c="$STAGE_CAP" 'BEGIN { exit !(w <= c) }' || die "worst case above STAGE_CAP: nothing rented"
  awk -v l="$left" -v w="$worst" -v k="$MIN_CREDIT_AFTER" 'BEGIN { exit !(l - w >= k) }' || die "credit \$$left - worst \$$worst < \$$MIN_CREDIT_AFTER: nothing rented (never bill the card)"
  echo "instances labelled ${PREFIX}* now (should be none):"; mine || die "could not list instances"
  echo "stage gate passed"
}

cmd_create() {
  local key body id st ip i ids="" p r price
  rm -f "$KEYF" "$KEYF.pub"
  ssh-keygen -q -t ed25519 -N '' -C "$LABEL" -f "$KEYF" || die "ssh-keygen failed"
  key=$(api POST ssh-keys "$(jq -nc --arg n "$LABEL" --arg k "$(cat "$KEYF.pub")" '{name: $n, ssh_key: $k}')" | jq -r '.ssh_key.id // empty')
  if [ -z "$key" ]; then
    sleep 10; key=$(api GET "ssh-keys?per_page=500" | jq -r --arg l "$LABEL" '[.ssh_keys[]? | select(.name == $l) | .id] | if length == 1 then .[0] else empty end')
  fi
  [ -n "$key" ] || die "could not register the ssh key"
  setenv KEY_ID "$key"; echo "ssh key registered"
  id=""
  # the key also goes in by cloud-config (user_data), and port 22 is opened in ufw: on GPU plans the VM came up
  # running/ok but never accepted our ssh (2026-12-16 and 2026-12-20 benches)
  ud=$(printf '#cloud-config\nssh_authorized_keys:\n  - %s\nruncmd:\n  - [sh, -c, "ufw allow 22/tcp || true"]\n' "$(cat "$KEYF.pub")" | base64 -w0)
  while read -r p r price; do
    body=$(jq -nc --arg r "$r" --arg p "$p" --argjson o "$OS_ID" --arg l "$LABEL" --arg t "$TAG" --arg k "$key" --arg u "$ud" \
      '{region: $r, plan: $p, os_id: $o, label: $l, hostname: $l, tags: [$t], sshkey_id: [$k], user_data: $u, backups: "disabled", enable_ipv6: false}')
    echo "create: $p in $r"
    id=$(api POST instances "$body" | jq -r '.instance.id // empty')
    if [ -z "$id" ] && [[ "$(lastcode)" != 4* ]]; then   # lost answer: it may exist; never POST twice
      for i in 1 2 3 4 5 6; do sleep 20; ids=$(mine | awk -v l="$LABEL" '$2 == l { print $1 }'); [ -n "$ids" ] && break; done
      [ "$(echo "$ids" | grep -c .)" -le 1 ] || die "more than one instance labelled $LABEL (destroy step removes all)"
      id=$ids; [ -n "$id" ] && echo "create answer was lost; adopted instance $id by its label"
    fi
    [ -n "$id" ] && { setenv PLAN "$p"; setenv REGION "$r"; setenv PRICE "$price"; break; }
    echo "  refused (HTTP $(lastcode)); trying the next option"
  done < "$T/candidates.keep"
  if [ -z "$id" ]; then
    [ "${ACTION:-}" = stage ] && { echo "every option was refused: this shard gets no VM (its stars stay for a later stage)"; mkdir -p "res/results/$STAGE/$LABEL"; echo refused > "res/results/$STAGE/$LABEL/NO_VM"; return 0; }
    die "every option was refused (Vultr's answers above)"
  fi
  setenv VM_ID "$id"; setenv VM_START "$(date +%s)"
  setenv KILL_AT $(( VM_START + WATCHDOG_MIN * 60 ))
  # watchdog: survives this step (GitHub ends a job's processes only when the job ends); destroys at KILL_AT regardless
  # the key is un-exported above, so it is handed to this one child explicitly (without it the watchdog died at once)
  VULTR_API_KEY="$VULTR_API_KEY" setsid nohup bash scripts/vultr_cal_cmb.sh watchdog "$id" "$KILL_AT" > "$T/watchdog.log" 2>&1 < /dev/null &
  echo "instance $id ($LABEL) created: $PLAN in $REGION, \$$(printf '%.3f' "$PRICE")/h; watchdog destroys it at $(date -u -d "@$KILL_AT" +%T)Z"
  for i in $(seq 1 75); do
    read -r st ip < <(api GET "instances/$id" | jq -r '"\(.instance.status)/\(.instance.power_status)/\(.instance.server_status) \(.instance.main_ip)"')
    [ "${st%%/*}" = active ] && [ -n "$ip" ] && [ "$ip" != 0.0.0.0 ] && break
    # Vultr removed the new VM itself (run 50642356233: 404 from the first poll on, nothing billed): stop after 3 x 404
    if [ "$(lastcode)" = 404 ]; then n404=$(( ${n404:-0} + 1 )); [ "$n404" -ge 3 ] && die "VANISHED: Vultr removed instance $id right after creating it (HTTP 404 x3)"; else n404=0; fi
    sleep 20
  done
  [ "${st%%/*}" = active ] && [ "$ip" != 0.0.0.0 ] || die "instance not active after 25 min ($st)"
  setenv VM_IP "$ip"; echo "active: $st after $(( $(date +%s) - VM_START )) s"
  for i in $(seq 1 42); do
    ssh "${SSHO[@]}" "root@$ip" true 2> /dev/null && { echo "ssh answers after $(( $(date +%s) - VM_START )) s"; return 0; }
    if [ $((i % 6)) = 0 ]; then
      tcp=closed; timeout 8 bash -c "exec 3<>/dev/tcp/$ip/22" 2>/dev/null && tcp=open
      ps=$(api GET "instances/$id" | jq -r '"\(.instance.status)/\(.instance.power_status)/\(.instance.server_status)"')
      echo "  waiting for ssh ($ps; tcp/22 $tcp; ssh says: $(ssh "${SSHO[@]}" -o LogLevel=INFO "root@$ip" true 2>&1 | tail -1 | head -c 160))"
      # fail fast (credit): powered off, or port 22 still closed 16 min after creation
      case "$ps" in */stopped/*) echo "  VM powered itself off: giving up"; break;; esac
      [ "$tcp" = closed ] && [ $(( $(date +%s) - VM_START )) -gt 960 ] && { echo "  port 22 still closed after 16 min: giving up"; break; }
    fi
    sleep 20
  done
  ssh "${SSHO[@]}" -v "root@$ip" true 2>&1 | grep -iE 'connect|auth|denied|offer|banner|refused|timed' | tail -12 | sed 's/^/  ssh -v: /'
  die "ssh does not answer"
}

cmd_start() {
  conf
  [ -n "${VM_ID:-}" ] || { [ "$ACTION" = stage ] && { echo "no VM for this shard"; return 0; }; die "no VM"; }
  [ -n "${VM_IP:-}" ] || die "no VM address"
  local stg=$T/stg stop_new
  rm -rf "$stg"; mkdir -p "$stg"
  stop_new=$(( VM_START + SEARCH_MIN * 60 ))   # no star starts after this; the poll wraps up before the watchdog
  setenv STOP_NEW "$stop_new"
  if [ -n "${SHARD_I:-}" ]; then awk -v n="$MACHINES" -v i="$SHARD_I" '(NR - 1) % n == i' "$LIST" > "$stg/stars.txt"; else cp "$LIST" "$stg/stars.txt"; fi
  echo "this VM's list: $(grep -c . "$stg/stars.txt") stars"
  git archive --format=tar -o "$stg/src.tar" HEAD && tar rf "$stg/src.tar" -C "$stg" stars.txt \
    && printf '%s\n' ${POD_ENV:-} "KR_COMMIT=${GITHUB_SHA:-unknown}" > "$stg/pod.env" && tar rf "$stg/src.tar" -C "$stg" pod.env \
    && gzip -nf "$stg/src.tar" || die "staging failed"
  ssh "${SSHO[@]}" "root@$VM_IP" 'mkdir -p /root/kepler' && scp -q "${SSHO[@]}" "$stg/src.tar.gz" "root@$VM_IP:/root/src.tgz" \
    && scp -q "${SSHO[@]}" scripts/vultr_cmb_vm.sh "root@$VM_IP:/root/kr_vm.sh" || die "upload failed"
  rm -rf "$stg"
  ssh "${SSHO[@]}" "root@$VM_IP" "setsid nohup bash /root/kr_vm.sh $stop_new > /root/vm.log 2>&1 < /dev/null & sleep 3; cat /root/kr_phase" \
    || die "could not start the run on the VM"
  echo "started; no new star after $(date -u -d "@$stop_new" +%T)Z"
}

pull() {   # result files so far -> $D/live (extract to scratch, merge only on success)
  local D=$1
  mkdir -p "$D/live"; rm -rf "$D/live/.new"; mkdir -p "$D/live/.new"
  timeout 300 ssh "${SSHO[@]}" "root@$VM_IP" 'cd /root/out 2>/dev/null && tar czf - stars $(ls -d p_* 2>/dev/null) 2>/dev/null' \
    | tar xzf - -C "$D/live/.new" 2>/dev/null && cp -a "$D/live/.new/." "$D/live/" && echo "pulled $(ls "$D/live/stars" 2>/dev/null | wc -l) results"
  rm -rf "$D/live/.new"
}

cmd_poll() {
  [ -n "${VM_ID:-}" ] || { echo "no VM"; return 0; }
  poll_; }
poll_() {   # until the run is done or the wrap-up time; a timeline of result counts every minute; pull every 5 min
  conf
  local D=res/results/$STAGE/$LABEL wrap=$(( KILL_AT - 7 * 60 )) ph last="" miss=0 n lastpull=0
  mkdir -p "$D"; setenv RES_D "$D"
  while [ "$(date +%s)" -lt "$wrap" ]; do
    ph=$(timeout 60 ssh "${SSHO[@]}" "root@$VM_IP" 'echo "$(ls /root/out/stars 2>/dev/null | wc -l) $(stat -c %Y /root/searching 2>/dev/null || echo 0) $(cat /root/kr_phase 2>/dev/null)"' 2> /dev/null | head -1)
    if [ -z "$ph" ]; then miss=$((miss + 1)); echo "$(date -u +%T) no answer over ssh ($miss)"; [ "$miss" -ge 8 ] && break
    else
      miss=0; read -r n s phase <<< "$ph"; echo "$(date +%s) $n $s $phase" >> "$D/timeline.txt"
      [ "$phase" != "$last" ] && { echo "$(date -u +%T) phase: $phase"; timeout 60 ssh "${SSHO[@]}" "root@$VM_IP" "tail -n 8 /root/vm.log" 2> /dev/null | sed 's/^/  vm: /'; last=$phase; }
      case "$phase" in done*) echo "VM finished: $phase ($n results)"; [ "${n:-0}" -gt 0 ] || { echo "::error::the VM finished without any result"; return 1; }; return 0;; esac
      if [ $(( $(date +%s) - lastpull )) -ge 300 ] && [ "${n:-0}" -gt 0 ]; then pull "$D"; lastpull=$(date +%s); fi
    fi
    sleep 60
  done
  echo "wrap-up time reached (watchdog at $(date -u -d "@$KILL_AT" +%T)Z): fetching what there is"
}

cmd_fetch() {
  conf
  local D=${RES_D:-res/results/$STAGE/$LABEL}
  [ -n "${VM_IP:-}" ] || { echo "no VM, nothing to fetch"; return 0; }
  mkdir -p "$D/batches"
  pull "$D" || echo "WARNING: final live pull failed"
  timeout 240 ssh "${SSHO[@]}" "root@$VM_IP" 'bash /root/kepler/scripts/pod_batch.sh' > "$D/batches.txt" 2>/dev/null || echo "batching failed"
  timeout 300 scp -q "${SSHO[@]}" "root@$VM_IP:/root/out/batches/*.tgz" "$D/batches/" 2>/dev/null || echo "no batches copied"
  while read -r b size sha n; do [ -n "$b" ] || continue
    [ "$(sha256sum < "$D/batches/$b.tgz" 2>/dev/null | cut -c1-64)" = "$sha" ] || { echo "BATCH $b CHECKSUM MISMATCH: removed"; rm -f "$D/batches/$b.tgz"; }
  done < "$D/batches.txt"
  for f in run.log vm.log build.log unit.log stars_canon.txt exit_status; do timeout 60 scp -q "${SSHO[@]}" "root@$VM_IP:/root/$f" "$D/$f" 2>/dev/null; done
  cp "$D/stars_canon.txt" "$D/expected.txt" 2>/dev/null; cp "$D/exit_status" "$D/pod_exit.txt" 2>/dev/null   # Vast launcher names
  timeout 60 ssh "${SSHO[@]}" "root@$VM_IP" 'nvidia-smi; nproc; free -g; cat /root/searching_info 2>/dev/null' > "$D/machine.txt" 2>&1
  echo "plan ${PLAN:-?} region ${REGION:-?} price ${PRICE:-?}/h vm_start ${VM_START:-?} stop_new ${STOP_NEW:-?}" >> "$D/machine.txt"
  echo "== machine"; cat "$D/machine.txt"
  echo "== run.log (tail)"; tail -n 30 "$D/run.log" 2>/dev/null
  python3 tools/vultr_cmb_rate.py "$D" "${PRICE:-0}" "${VM_START:-0}" | tee "$D/rate.txt" || true
}

cmd_destroy() {
  local id rest rc=0 left i
  API_TRIES=3 API_MAX_TIME=20
  rm -f "$KEYF" "$KEYF.pub" "$T/kr_known_hosts"
  if [ -n "${VM_ID:-}" ]; then destroy_id "$VM_ID" || rc=1; fi
  while read -r id rest; do
    [ -n "$id" ] && [ "$id" != "${VM_ID:-}" ] && { echo "also destroying $id ($rest)"; destroy_id "$id" || rc=1; }
  done < <(mine)
  for id in $({ echo "${KEY_ID:-}"; api GET "ssh-keys?per_page=500" | jq -r --arg p "$PREFIX" '.ssh_keys[]? | select(.name | startswith($p)) | .id'; } | grep . | sort -u); do
    api DELETE "ssh-keys/$id" > /dev/null && echo "deleted ssh key $id"
  done
  for i in 1 2 3 4 5 6; do sleep 10; left=$(mine) || { echo "ERROR: could not list instances" >&2; exit 1; }; [ -z "$left" ] && break; done
  echo "== this run's instances now: ${left:-(none)}"
  if [ -n "${VM_START:-}" ] && [ -n "${PRICE:-}" ]; then
    awk -v s="$VM_START" -v n="$(date +%s)" -v p="$PRICE" 'BEGIN { h = (n - s) / 3600; printf "VM ran %.2f h: about $%.2f (if a started hour is billed whole: $%.2f)\n", h, h * p, int(h + 0.9999) * p }'
  fi
  echo "credit remaining after pending charges: \$$(credit_left) (before: \$${CREDIT_BEFORE:-?})"
  [ -z "$left" ] || { echo "ERROR: instance(s) of $PREFIX remain: destroy them in the Vultr console" >&2; exit 1; }
  exit $rc
}

cmd_check() {   # independent of the bench job's state
  local left id rest i
  for i in 1 2 3; do
    left=$(mine) || { echo "could not list instances (try $i)"; sleep 15; left="?"; continue; }
    [ -z "$left" ] && break
    echo "$left" | while read -r id rest; do echo "destroying $id ($rest)"; destroy_id "$id"; done
    sleep 20
  done
  for id in $(api GET "ssh-keys?per_page=500" | jq -r --arg p "$PREFIX" '.ssh_keys[]? | select(.name | startswith($p)) | .id'); do
    api DELETE "ssh-keys/$id" > /dev/null && echo "deleted leftover ssh key $id"; done
  echo "instances labelled ${PREFIX}* now: ${left:-none}"
  echo "credit remaining after pending charges: \$$(credit_left)"
  [ -z "$left" ] || { echo "::error::instances labelled ${PREFIX}* still listed (or list unreadable): $left"; exit 1; }
}

cmd_steady() {   # after create: watch the new VM until ssh has worked for STEADY_S in a row (some CPU plans go silent a minute after boot)
  [ -n "${VM_IP:-}" ] || die "no VM"
  local t0 ok=0 bad=0 out st tcp i=0 rebooted=0
  t0=$(date +%s)
  while [ $(( $(date +%s) - t0 )) -lt "${STEADY_MAX:-1500}" ]; do
    i=$((i + 1))
    if out=$(timeout 25 ssh "${SSHO[@]}" "root@$VM_IP" 'echo "up $(cut -d. -f1 /proc/uptime)s boot $(cut -c1-8 /proc/sys/kernel/random/boot_id) cloud-init: $(cloud-init status 2>&1 | head -1); ufw: $(ufw status 2>/dev/null | head -1); fail2ban: $(systemctl is-active fail2ban)"' 2>&1); then
      [ "$bad" -gt 0 ] && ok=0; bad=0; [ "$ok" = 0 ] && ok=$(date +%s)
    else bad=$((bad + 1)); ok=0; out="NO SSH ($(echo "$out" | tail -1 | head -c 120))"; fi
    if [ $((i % 3)) = 1 ] || [ "$bad" -gt 0 ]; then
      tcp=closed; timeout 8 bash -c "exec 3<>/dev/tcp/$VM_IP/22" 2>/dev/null && tcp=open
      st=$(api GET "instances/$VM_ID" | jq -r '"\(.instance.status)/\(.instance.power_status)/\(.instance.server_status) ip \(.instance.main_ip)"' || true)
      echo "$(date -u +%T) $st tcp/22 $tcp | $out"
    fi
    [ "$ok" != 0 ] && [ $(( $(date +%s) - ok )) -ge "${STEADY_S:-240}" ] && { echo "steady: ssh worked for ${STEADY_S:-240} s in a row"; return 0; }
    if [ "$bad" -ge 12 ] && [ "$rebooted" = 0 ]; then echo "silent for $bad tries: one reboot"; api POST "instances/$VM_ID/reboot" '{}' > /dev/null || true; rebooted=1; fi
    sleep 15
  done
  die "VM never became steady"
}

cmd_diag() {   # find the step after which the VM goes silent; then reboot it by the API and read the journal of the lost boot
  local O=res/cal c n=0; mkdir -p "$O"
  s() { timeout "${2:-400}" ssh -n "${SSHO[@]}" "root@$VM_IP" "$1" 2>&1; }
  alive() { local i; for i in 1 2 3; do timeout 25 ssh -n "${SSHO[@]}" "root@$VM_IP" true 2>/dev/null && return 0; sleep 10; done; return 1; }
  s 'systemctl list-units --type=service --state=running --no-legend | cut -c1-80; dpkg -l | grep -iE "fail2ban|needrestart|firewall" ; cat /etc/netplan/*.yaml; iptables -S | head -40; nproc; free -m' | tee "$O/before.txt"
  while read -r c; do
    n=$((n + 1)); echo "== $(date -u +%T) step $n: $c"
    s "export DEBIAN_FRONTEND=noninteractive NEEDRESTART_SUSPEND=1; $c" 500 > "$O/step$n.txt"; echo "exit $?"; tail -3 "$O/step$n.txt" | cut -c1-200
    sleep 20
    if ! alive; then echo "LOST after step $n"; break; fi
  done <<'STEPS'
sleep 100; echo slept
apt-get update -q
apt-get install -y -q --no-install-recommends python3 git curl ca-certificates
apt-get install -y -q --no-install-recommends binutils libomp-dev
apt-get install -y -q --no-install-recommends clang libclang-rt-18-dev
apt-get install -y -q --no-install-recommends linux-tools-generic
apt-get install -y -q linux-tools-$(uname -r)
timeout 60 bash -c 'for i in $(seq 16); do (while :; do :; done) & done; wait'; echo load done
STEPS
  api GET "instances/$VM_ID" | jq -r '"api: \(.instance.status)/\(.instance.power_status)/\(.instance.server_status) ip \(.instance.main_ip)"'
  if ! alive; then
    ping -c 3 -W 3 "$VM_IP" | tail -2; echo "reboot by the API"; api POST "instances/$VM_ID/reboot" '{}' > /dev/null
    for n in $(seq 20); do sleep 15; alive && { echo "back after reboot"; break; }; done
  fi
  s 'last -x | head; journalctl --list-boots --no-pager; journalctl -b -1 -n 250 --no-pager' > "$O/journal_lost_boot.txt"; tail -60 "$O/journal_lost_boot.txt" | cut -c1-220
}

cmd_onlost() {   # the poll lost the VM: state by the API, reboot, then the evidence of the lost boot
  local O=res/cal i; mkdir -p "$O"
  api GET "instances/$VM_ID" | jq -r '"api: \(.instance.status)/\(.instance.power_status)/\(.instance.server_status) ip \(.instance.main_ip)"'
  echo "$(date -u +%T) reboot by the API"; api POST "instances/$VM_ID/reboot" '{}' > /dev/null || true
  for i in $(seq 24); do sleep 15
    timeout 25 ssh -n "${SSHO[@]}" "root@$VM_IP" 'last -x | head -5; journalctl --list-boots --no-pager; journalctl -b -1 -n 500 --no-pager' > "$O/journal_lost_boot.txt" 2>/dev/null && { echo "$(date -u +%T) back after the reboot"; break; }
  done
  timeout 120 ssh -n "${SSHO[@]}" "root@$VM_IP" 'cd /root/results && tar czf - .' 2>/dev/null | tar xzf - -C "$O" || true
  cat "$O/STATUS.txt"; cat "$O/network_trouble.txt" 2>/dev/null | head -60; tail -90 "$O/journal_lost_boot.txt" | cut -c1-200
}

cmd_watchdog() {
  local id=$1 at=$2
  while [ "$(date +%s)" -lt "$at" ]; do sleep 20; done
  API_TRIES=3 API_MAX_TIME=30
  if api GET "instances/$id" > /dev/null 2>&1; then echo "$(date -u +%T) WATCHDOG: destroying $id"; destroy_id "$id"
  else echo "$(date -u +%T) watchdog: $id already gone ($(lastcode))"; fi
}

case "${1:-}" in
  info|gate|settings|create|steady|diag|onlost|start|poll|fetch|destroy|check) "cmd_$1";;
  watchdog) shift; cmd_watchdog "$@";;
  *) die "usage: $0 info|settings|create|start|poll|fetch|destroy|check|watchdog";;
esac
