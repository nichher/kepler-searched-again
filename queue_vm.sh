#!/bin/bash
# Runner side of .github/workflows/queue-vm.yml (settings in queue-vm.conf): ONE CPU VM in Chicago per run, paid from free credit.
# The API key goes to api.vultr.com on curl's stdin only: never printed, never sent to the VM. Only instances labelled queue<this run id>-* are
# ever destroyed. Inputs and results pass through this runner as ciphertext only: the VM makes a throw-away key, opens the inputs itself, and
# encrypts its results to keys/cmb_pub.pem before they leave it.
set -uo pipefail
T=${RUNNER_TEMP:-/tmp}
PREFIX=queue${GITHUB_RUN_ID:-local}-
LABEL=${PREFIX}${GITHUB_RUN_ATTEMPT:-1}${SHARD_I:+-s$SHARD_I}   # stage: one VM per shard
TAG=kr-queue
KEYF=$T/kr_vm_key
SSHO=(-i "$KEYF" -o BatchMode=yes -o StrictHostKeyChecking=accept-new -o UserKnownHostsFile="$T/kr_known_hosts"
      -o ConnectTimeout=20 -o ServerAliveInterval=30 -o ServerAliveCountMax=4 -o LogLevel=ERROR)
setenv() { echo "$1=$2" >> "${GITHUB_ENV:-/dev/null}"; export "$1=$2"; }
export -n VULTR_API_KEY 2>/dev/null || true
die() { echo "ERROR: $*" >&2; exit 1; }
needkey() { [ -n "${VULTR_API_KEY:-}" ] || die "the GitHub secret VULTR_API_KEY is missing or empty in this repository: nothing was called"; }
case "${1:-}" in key|feed|poll|fetch) ;; *) needkey;; esac   # VM-side steps (ssh only) get no key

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
  [ -f queue-vm.conf ] && source queue-vm.conf
  ACTION=${ACTION:-off}; [ "${REGIONS:-}" = ord ] && [ "${REGIONS_ONLY:-0}" = 1 ] || die "Chicago (ord) only"; [ "${MACHINES:-1}" = 1 ] || die "one machine only"
  WATCHDOG_MIN=${WATCHDOG_MIN:-75}; SEARCH_MIN=${SEARCH_MIN:-60}; MAX_USD=${MAX_USD:-5}; MIN_CREDIT_AFTER=${MIN_CREDIT_AFTER:-20}
  if [ "$ACTION" = stage ]; then   # production stage: MACHINES VMs (one per shard), total worst case <= STAGE_CAP
    MACHINES=${MACHINES:-1}; STAGE_CAP=${STAGE_CAP:-0}; MIN_CREDIT_AFTER=${MIN_CREDIT_AFTER:-10}
    [[ "$MACHINES" =~ ^[0-9]+$ ]] && [ "$MACHINES" -ge 1 ] && [ "$MACHINES" -le 12 ] || die "MACHINES must be 1..12"
    [[ "$WATCHDOG_MIN" =~ ^[0-9]+$ ]] && [ "$WATCHDOG_MIN" -ge 30 ] && [ "$WATCHDOG_MIN" -le 300 ] || die "WATCHDOG_MIN must be 30..320"
    [[ "$SEARCH_MIN" =~ ^[0-9]+$ ]] && [ "$SEARCH_MIN" -le $((WATCHDOG_MIN - 20)) ] || die "SEARCH_MIN must be <= WATCHDOG_MIN - 20"
    awk -v m="$STAGE_CAP" 'BEGIN { exit !(m > 0 && m <= 3) }' || die "STAGE_CAP must be in (0, 120]"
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
  [ "$ACTION" = stage ] || die "ACTION=$ACTION: nothing is rented"
  local left hrs pmax worst
  left=$(credit_left) || die "could not read the account"
  hrs=$(( (WATCHDOG_MIN + 59) / 60 ))
  api GET "plans?type=all&per_page=500" > "$T/plans.json" || die "plan list failed"
  pmax=$(for p in $PLANS; do price_of "$p"; done | sort -g | tail -1); [ -n "$pmax" ] || die "no plan of PLANS is listed"
  worst=$(awk -v n="$MACHINES" -v p="$pmax" -v h="$hrs" 'BEGIN { printf "%.2f", n * p * h }')
  echo "stage gate: $MACHINES machines x \$$pmax/h x $hrs h = \$$worst worst case; STAGE_CAP \$$STAGE_CAP; credit left \$$left; keep >= \$$MIN_CREDIT_AFTER"
  awk -v w="$worst" -v c="$STAGE_CAP" 'BEGIN { exit !(w <= c) }' || die "worst case above STAGE_CAP: nothing rented"
  awk -v l="$left" -v w="$worst" -v k="$MIN_CREDIT_AFTER" 'BEGIN { exit !(l - w >= k) }' || die "credit \$$left - worst \$$worst < \$$MIN_CREDIT_AFTER: nothing rented (never bill the card)"
  awk -v s="${SPENT:-99}" -v w="$worst" 'BEGIN { exit !(s + w <= 10) }' || die "queue so far \$${SPENT:-?} + worst \$$worst > \$10: nothing rented"
  echo "queue so far \$$SPENT, worst after this stage \$$(awk -v s="$SPENT" -v w="$worst" 'BEGIN { print s + w }') of \$10"
  fees || die "monthly fees: nothing rented"
  echo "stage gate passed"
}

fees() {   # sum of the monthly prices of everything on the account + ours <= FEE_OK (688 was accepted; 922 and more were refused)
  local js p sum=0 m label="other queue machine"
  api GET "plans?type=all&per_page=500" > "$T/plans.json" && js=$(api GET "instances?per_page=500") || return 1
  [ -z "$(echo "$js" | jq -r '.instances[]? | select(.label | test("^queue")) | .id')" ] || { echo "$label is there already"; return 1; }
  for p in $(echo "$js" | jq -r '.instances[]?.plan') "${PLANS%% *}"; do m=$(jq -r --arg p "$p" '[.plans[] | select(.id == $p)][0].monthly_cost // 9999' "$T/plans.json"); sum=$(awk -v a="$sum" -v b="$m" 'BEGIN { print a + b }'); done
  echo "monthly fees with this machine: \$$sum (limit used here \$${FEE_OK:-688})"; awk -v s="$sum" -v l="${FEE_OK:-688}" 'BEGIN { exit !(s <= l) }'
}

cmd_create() {
  conf; fees || die "nothing rented"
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
  setsid nohup bash queue_vm.sh watchdog "$id" "$KILL_AT" > "$T/watchdog.log" 2>&1 < /dev/null &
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

vm() { timeout "${VT:-60}" ssh "${SSHO[@]}" "root@$VM_IP" "$@"; }
cmd_key() {   # throw-away key made on the VM; only its public half comes here
  scp -q "${SSHO[@]}" vm.sh keys/cmb_pub.pem "root@$VM_IP:/root/" && vm 'umask 077; mkdir -p /root/e /root/in; openssl genpkey -algorithm RSA -pkeyopt rsa_keygen_bits:3072 -out /root/e/eph.pem 2>/dev/null; openssl pkey -in /root/e/eph.pem -pubout' > "$T/eph_pub.pem" && grep -q 'BEGIN PUBLIC KEY' "$T/eph_pub.pem" || die "no key from the VM"
  VT=600 vm 'nohup bash /root/vm.sh setup > /root/setup.log 2>&1 < /dev/null & exit 0'
}
cmd_feed() {   # ciphertext from the branch queue-drop (and the state of an earlier run) to the VM, which opens it
  conf; local d=vd/$GITHUB_RUN_ID i n
  for i in $(seq 1 90); do git fetch -q --depth 1 origin queue-drop 2>/dev/null && git cat-file -e "FETCH_HEAD:$d/READY" 2>/dev/null && break; [ "$i" = 90 ] && die "no inputs after 30 min"; sleep 20; done
  mkdir -p "$T/drop"; git archive FETCH_HEAD "$d" | tar x -C "$T/drop" --strip-components=2
  if [ -n "${STATE_RUN:-}" ]; then
    [[ "$STATE_RUN" =~ ^[0-9]+$ ]] || die "bad STATE_RUN"; n=$(gh api "repos/$GITHUB_REPOSITORY/actions/runs/$STATE_RUN/artifacts?per_page=100" --jq '.artifacts[] | select(.name | startswith("queue-state-")) | .id' | head -1)
    gh api "repos/$GITHUB_REPOSITORY/actions/artifacts/$n/zip" > "$T/s.zip" && unzip -q -o "$T/s.zip" -d "$T/s" && cp "$T/s/state.enc" "$T/drop/" && rm -rf "$T/s" "$T/s.zip" || die "state of run $STATE_RUN not there"
  fi
  timeout 1500 scp -q "${SSHO[@]}" "$T"/drop/* "root@$VM_IP:/root/in/" && VT=1200 vm "bash /root/vm.sh open" || die "the VM could not open the inputs"
  vm "nohup bash /root/vm.sh run '$STAGE' $(( KILL_AT - (${WRAP_MIN:-20} + ${LAST_MIN:-5}) * 60 )) > /root/run.log 2>&1 < /dev/null & exit 0"; echo "started"
}
pull() { mkdir -p out state; VT=900 vm "bash /root/vm.sh pack" && timeout 900 scp -q "${SSHO[@]}" "root@$VM_IP:/root/res/out.*" out/ && timeout 900 scp -q "${SSHO[@]}" "root@$VM_IP:/root/res/state.*" state/ && cp state/state.k.enc out/; }
cmd_poll() {
  conf; local wrap=$(( KILL_AT - ${WRAP_MIN:-20} * 60 )) x last="" miss=0 lp; lp=$(date +%s)
  while [ "$(date +%s)" -lt "$wrap" ]; do
    x=$(vm 'tail -n 1 /root/status.txt; [ -f /root/DONE ] && echo finished; true' 2>/dev/null) || { miss=$((miss + 1)); echo "$(date -u +%T) no answer over ssh ($miss)"; [ "$miss" -ge 8 ] && { echo "::error::the machine does not answer"; return 1; }; sleep 60; continue; }
    miss=0; [ "$x" = "$last" ] || { echo "$(date -u +%T) $x"; last=$x; }
    case "$x" in *finished) return 0;; esac
    [ $(( $(date +%s) - lp )) -ge 2700 ] && { pull || echo "a copy in between failed"; lp=$(date +%s); }
    sleep 60
  done; echo "time is up: the rest is for a later stage"
}
cmd_fetch() { pull || { sleep 30; pull; }; ls -l out state | awk '{ print $5, $9 }'; }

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

cmd_watchdog() {
  local id=$1 at=$2
  while [ "$(date +%s)" -lt "$at" ]; do sleep 20; done
  API_TRIES=3 API_MAX_TIME=30
  if api GET "instances/$id" > /dev/null 2>&1; then echo "$(date -u +%T) WATCHDOG: destroying $id"; destroy_id "$id"
  else echo "$(date -u +%T) watchdog: $id already gone ($(lastcode))"; fi
}

case "${1:-}" in
  gate|settings|create|key|feed|poll|fetch|destroy|check) "cmd_$1";;
  watchdog) shift; cmd_watchdog "$@";;
  *) die "usage: $0 info|settings|create|start|poll|fetch|destroy|check|watchdog";;
esac
