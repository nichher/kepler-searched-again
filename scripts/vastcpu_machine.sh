#!/bin/bash
# Vast CPU batch, one machine end to end (runs on the GitHub-hosted runner; .github/workflows/vast-cpu.yml).
# Pattern of scripts/kbonus_vast_machine.sh (offer search, bid, ssh, upload, pull, destroy on every exit path), but
# for CPU work: the cheapest INTERRUPTIBLE offer by $ per effective CPU core-hour among offers with >= MIN_CORES
# effective cores (GPU ignored); jobs are claimed from the shared queue $CTL/todo.txt a few at a time (flock), so the
# machines share the work; results are pulled every PULL_MIN minutes into res/m/<label>/ (a lost machine loses only
# what was not pulled yet: its unfinished jobs go back to the queue).
# Spend: every rental first RESERVES bid+storage x HOURS (its self-destroy guard) in $CTL/ledger.txt; no rental may
# push the reserved total over CAP_USD. When the machine is gone the reservation is replaced by rate x hours used.
# Usage: vastcpu_machine.sh SLOT ATTEMPT   env: KLAB CTL CAP_USD BID_MAX BID_MULT MIN_CORES MIN_RAM_GB HOURS HARD_BY
#        PULL_MIN DL_PRICE_MAX SKIP_IPS SKIP_OFFERS SKIP_GEO   exit: 0 queue done | 2 no offer/create failed | 3 never
#        reachable/setup failed | 5 no time/budget | 6 preempted/lost
set -u -o pipefail
SLOT=$1; ATT=$2; LABEL="$KLAB-m$SLOT-$ATT"
log() { echo "[$LABEL $(date -u +%TZ)] $*"; }
. "$(dirname "$0")/bigrun_lib.sh"      # V (timeout-wrapped vastai), br_mark_unconfirmed
export BR_MARK_DIR=res
DISK_GB=${MIN_DISK:-40}; BID_MAX=${BID_MAX:-0.15}; BID_MULT=${BID_MULT:-1.25}; HOURS=${HOURS:-5}
weight() { case "$1/$2" in tv/cmp|n01/*) echo 4;; *) echo 1;; esac; }
left_s() { echo $(( HARD_BY - $(date +%s) )); }
[ "$(left_s)" -gt $(( 75 * 60 )) ] || { log "less than 75 min of job time left: not renting"; exit 5; }
[ -s "$CTL/todo.txt" ] || { log "queue empty: not renting"; exit 0; }

ONDEMAND=0; offer=""
if [ -n "${ONDEMAND_MAX:-}" ]; then   # on-demand (non-preemptible) first if the cheapest one fits ONDEMAND_MAX $/h all-in
  qo="cpu_cores_effective>=${MIN_CORES:-32} cpu_ram>=${MIN_RAM_GB:-32} reliability>0.95 inet_down>=${MIN_INET:-100} disk_space>=$DISK_GB verified=true rentable=true"
  offer=$(V search offers "$qo" --type=on-demand --storage "$DISK_GB" -o 'dph_total' --raw | jq -c --arg skip "${SKIP_IPS:-}" --arg skipo "${SKIP_OFFERS:-}" \
    --arg geo "${SKIP_GEO-China|Hong Kong}" --argjson omax "$ONDEMAND_MAX" --argjson disk "$DISK_GB" \
    --argjson dlmax "${DL_PRICE_MAX:-0.02}" --argjson mc "${MIN_CORES:-32}" \
    '[.[] | select((.public_ipaddr // "") as $ip | ($skip | split(" ") | index($ip)) | not)
          | select((.id | tostring) as $o | ($skipo | split(" ") | index($o)) | not)
          | select($geo == "" or ((.geolocation // "") | test($geo) | not))
          | select((.cpu_cores_effective // 0) >= $mc)
          | .bid = 0 | .min_bid = (.dph_total // 99) | .hourly = ((.dph_total // 99) + ((.storage_cost // 0) * $disk / 730))
          | select(.hourly <= $omax)
          | select((.inet_down_cost // 99) <= $dlmax)
          | .per_core = .hourly]
     | sort_by(.per_core) | .[0] // empty') || offer=""
  if [ -n "$offer" ]; then ONDEMAND=1; log "on-demand offer chosen (<= \$$ONDEMAND_MAX/h all-in)"; else log "no on-demand offer <= \$$ONDEMAND_MAX/h: falling back to interruptible"; fi
fi
if [ -z "$offer" ]; then
q="cpu_cores_effective>=${MIN_CORES:-32} cpu_ram>=${MIN_RAM_GB:-32} reliability>0.95 inet_down>=${MIN_INET:-100} disk_space>=$DISK_GB min_bid<=$BID_MAX verified=true rentable=true"
offer=$(V search offers "$q" --type=bid --storage "$DISK_GB" -o 'min_bid' --raw | jq -c --arg skip "${SKIP_IPS:-}" --arg skipo "${SKIP_OFFERS:-}" \
  --arg geo "${SKIP_GEO-China|Hong Kong}" --argjson bmax "$BID_MAX" --argjson bmult "$BID_MULT" --argjson disk "$DISK_GB" \
  --argjson dlmax "${DL_PRICE_MAX:-0.02}" --argjson mc "${MIN_CORES:-32}" \
  '[.[] | select((.public_ipaddr // "") as $ip | ($skip | split(" ") | index($ip)) | not)
        | select((.id | tostring) as $o | ($skipo | split(" ") | index($o)) | not)
        | select($geo == "" or ((.geolocation // "") | test($geo) | not))
        | select((.cpu_cores_effective // 0) >= $mc)
        | ([((.min_bid // 99) * $bmult), ((.min_bid // 99) + 0.01)] | max | . * 1000 | ceil / 1000) as $bid
        | select($bid <= $bmax)
        | .bid = $bid | .hourly = ($bid + ((.storage_cost // 0) * $disk / 730))
        | select((.inet_down_cost // 99) <= $dlmax)
        | .per_core = (.hourly / .cpu_cores_effective)]
   | sort_by(.per_core) | .[0] // empty')
fi
[ -n "$offer" ] || { log "no offer for: $q"; exit 2; }
oid=$(echo "$offer" | jq -r .id); bid=$(echo "$offer" | jq -r .bid); rate=$(echo "$offer" | jq -r '.hourly | . * 10000 | ceil / 10000')
cores=$(echo "$offer" | jq -r '.cpu_cores_effective | floor')
log "offer $oid: bid \$$bid/h (min_bid \$$(echo "$offer" | jq -r .min_bid)), all-in \$$rate/h, $cores eff. cores ($(echo "$offer" | jq -r .cpu_name)), $(echo "$offer" | jq -r '.cpu_ram / 1024 | floor') GB RAM, gpu $(echo "$offer" | jq -r .gpu_name), dl \$$(echo "$offer" | jq -r '.inet_down_cost // 0')/GB, $(echo "$offer" | jq -r .geolocation)"
# guard hours: never past the job deadline + 30 min, at most HOURS
gh=$(echo "$HOURS $(left_s)" | awk '{h=($2 + 1800) / 3600; if (h > $1) h = $1; printf "%.2f", h}')
resv=$(echo "$rate $gh" | awk '{printf "%.4f", $1 * $2}')
ok=$( ( flock 9
  tot=$(awk '{s += $NF} END{printf "%.4f", s + 0}' "$CTL/ledger.txt" 2>/dev/null)
  if awk -v t="$tot" -v r="$resv" -v c="$CAP_USD" 'BEGIN{exit !(t + r <= c)}'; then echo "RESERVE $LABEL $resv" >> "$CTL/ledger.txt"; echo yes; else echo "no $tot"; fi
  ) 9>"$CTL/lock")
[ "$ok" = yes ] || { log "budget: reserved so far ${ok#no } + this machine's worst case \$$resv would exceed CAP_USD \$$CAP_USD: not renting"; exit 5; }
settle() {   # replace the reservation by what the machine cost (rate x hours since create); $1 = seconds
  local used; used=$(echo "$rate ${1:-0}" | awk '{printf "%.4f", $1 * $2 / 3600}')
  ( flock 9; sed -i "s/^RESERVE $LABEL .*/USED $LABEL $used/" "$CTL/ledger.txt" ) 9>"$CTL/lock"
  log "cost: \$$used (${1:-0} s at \$$rate/h)"
}
guard="(sleep $(printf %.0f "$(echo "$gh * 3600" | bc -l)"); for t in 1 2 3 4 5; do curl -sSf --max-time 30 -X DELETE -H \"Authorization: Bearer \$CONTAINER_API_KEY\" https://console.vast.ai/api/v0/instances/\$CONTAINER_ID/ && break; sleep 60; done) > /root/guard.log 2>&1 &"
r=$(V create instance "$oid" --image nvidia/cuda:12.6.3-devel-ubuntu24.04 --disk "$DISK_GB" --ssh --direct --label "$LABEL" --onstart-cmd "$guard" $([ "$ONDEMAND" = 1 ] || echo "--bid_price $bid") --raw)
iid=$(echo "$r" | jq -r '.new_contract // empty' 2>/dev/null)
[ -n "$iid" ] || { log "create failed: $(echo "$r" | head -c 300)"; settle 0; echo "$oid" >> "$CTL/bad_offers"; exit 2; }
tc=$(date +%s); d=res/m/$LABEL; mkdir -p "$d"; echo "$oid" >> "$CTL/bad_offers"   # other slots must not try the same offer
echo "$(date -u +%FT%TZ) $LABEL $iid offer $oid rate $rate bid $bid cores $cores guard_h $gh" >> "$CTL/rentals.txt"
instance_listed() {   # 0 listed, 1 confirmed absent, 2 list unreadable
  local js; js=$(VAST_TIMEOUT=45 V show instances --raw 2>/dev/null) || return 2
  echo "$js" | jq -e 'type == "array"' >/dev/null 2>&1 || return 2
  echo "$js" | jq -e --argjson i "$iid" 'any(.[]; .id == $i)' >/dev/null 2>&1 && return 0; return 1
}
release() {   # unfinished claimed jobs back to the head of the queue
  [ -s "$CTL/claimed/$LABEL" ] || return 0
  ( flock 9
    while read -r id rest; do [ -e "$d/job/done/$id" ] || echo "$id $rest"; done < "$CTL/claimed/$LABEL" > "$CTL/rel.$LABEL"
    n=$(wc -l < "$CTL/rel.$LABEL"); cat "$CTL/rel.$LABEL" "$CTL/todo.txt" > "$CTL/todo.new" && mv "$CTL/todo.new" "$CTL/todo.txt"
    : > "$CTL/claimed/$LABEL"; rm -f "$CTL/rel.$LABEL"; echo "released $n unfinished jobs" ) 9>"$CTL/lock" | sed "s/^/[$LABEL] /"
}
cleanup() {
  local rc=$? t r2=2
  release
  VAST_TIMEOUT=45 V show instance "$iid" --raw 2>/dev/null | jq '{id, label, gpu_name, cpu_cores_effective, dph_total, min_bid, bid_price: (.bid_price // null),
    inet_down_cost, storage_cost, start_date, end_date, inet_down_billed: (.inet_down_billed // null), actual_status, intended_status, geolocation}' > "$d/instance.json" 2>/dev/null
  log "destroying $iid"
  for t in 1 2 3 4; do
    VAST_TIMEOUT=45 V destroy instance "$iid" -y >/dev/null 2>&1 || VAST_TIMEOUT=45 V destroy instance "$iid" >/dev/null 2>&1
    sleep 10; instance_listed; r2=$?
    [ "$r2" = 1 ] && { log "destroyed $iid (confirmed absent from a validated instance list)"; echo "$iid confirmed" >> "$CTL/destroyed.txt"; break; }
  done
  [ "$r2" = 1 ] || br_mark_unconfirmed "$LABEL" "$iid" "destroy unconfirmed (list read rc $r2)"
  settle $(( $(date +%s) - tc ))
  exit $rc
}
trap cleanup EXIT
trap 'exit 6' TERM INT
log "instance $iid; waiting for SSH"
S=""
for i in $(seq 44); do
  [ "$(left_s)" -gt 1800 ] || { log "job deadline near while booting"; break; }
  st=$(V show instance "$iid" --raw 2>/dev/null | jq -r '.actual_status // empty')
  if [ "$st" = running ]; then
    [ "${attached:-}" ] || { V attach ssh "$iid" "$(cat ~/.ssh/id_ed25519.pub)" > /dev/null 2>&1; attached=1; sleep 5; }
    url=$(V ssh-url "$iid" 2>/dev/null | tail -1)
    h=$(echo "$url" | sed -E 's#ssh://([^@]+)@([^:]+):([0-9]+).*#\1@\2#'); p=$(echo "$url" | sed -E 's#.*:([0-9]+)$#\1#')
    if [ -n "$h" ] && timeout 30 ssh -o StrictHostKeyChecking=no -o ConnectTimeout=10 -o BatchMode=yes -p "$p" "$h" true 2>/dev/null; then S="$h"; P=$p; break; fi
  fi
  sleep 15
done
[ -n "$S" ] || { log "never reachable (status ${st:-?})"; echo "${h:-}" | cut -d@ -f2 >> "$CTL/bad_ips"; exit 3; }
SSHT() { local t=$1; shift; timeout "$t" ssh -o ConnectTimeout=20 -o StrictHostKeyChecking=no -o ServerAliveInterval=30 -o BatchMode=yes -p "$P" "$S" "$@"; }
SCPT() { local t=$1; shift; timeout "$t" scp -q -o StrictHostKeyChecking=no -P "$P" "$@"; }
log "up at $S:$P after $(( $(date +%s) - tc )) s"
SSHT 120 'mkdir -p /root/job' && SCPT 900 "$CTL/payload.tgz" "$S:/root/job/payload.tgz" && SSHT 300 'cd /root/job && tar xzf payload.tgz && nproc && free -g | head -2' \
  || { log "upload failed"; echo "$S" | cut -d@ -f2 >> "$CTL/bad_ips"; exit 3; }
SSHT 60 "cd /root/job && (setsid nohup bash vastcpu_worker.sh setup > setup.log 2>&1 < /dev/null &); sleep 2"   # fully detached: an ssh timeout must not HUP apt/dpkg
ts=$(date +%s)
until SSHT 60 'test -f /root/job/setup_ok' 2>/dev/null; do
  if SSHT 60 'grep -q "failed" /root/job/setup.log' 2>/dev/null || [ $(( $(date +%s) - ts )) -gt 2700 ] || [ "$(left_s)" -lt 1800 ]; then
    log "setup failed or too slow:"; SSHT 60 'tail -40 /root/job/setup.log' 2>&1 | sed 's/^/    /'
    SCPT 120 "$S:/root/job/apt.log" "$d/apt.log" 2>/dev/null; SCPT 60 "$S:/root/job/setup.log" "$d/setup.log" 2>/dev/null; exit 3; fi
  sleep 30
done
log "setup done in $(( $(date +%s) - ts )) s"
SLOTS=$cores; [ -n "${SLOTS_OVERRIDE:-}" ] && SLOTS=$SLOTS_OVERRIDE
if [ -n "${GB_PER_SLOT:-}" ]; then   # memory cap on parallel jobs (NASA TPS in Octave: up to ~3 GB per star)
  rs=$(echo "$offer" | jq -r --argjson g "$GB_PER_SLOT" '(.cpu_ram / 1024 / $g) | floor'); [ "$rs" -ge 1 ] && [ "$rs" -lt "$SLOTS" ] && SLOTS=$rs
fi
CM=${CLAIM_MULT:-2}; CA=${CLAIM_ADD:-8}   # a machine holds at most CM x SLOTS + CA weight of claimed, unfinished jobs
log "job slots $SLOTS (cores $cores)"
SSHT 60 "cd /root/job && (setsid nohup bash vastcpu_worker.sh run $SLOTS > dispatcher.log 2>&1 < /dev/null &); sleep 3; test -f dispatcher_started" || { log "dispatcher did not start"; exit 3; }
mkdir -p "$CTL/claimed"; : >> "$CTL/claimed/$LABEL"
pending_w() {   # weight of claimed jobs without a pulled done marker
  local w=0 id tree kind set kic
  SSHT 60 'ls /root/job/done' > "$d/remote_done.txt" 2>/dev/null || true    # cheap: finished on the machine (pulled or not)
  while read -r id tree kind set kic; do
    [ -e "$d/job/done/$id" ] || grep -qxF "$id" "$d/remote_done.txt" || w=$((w + $(weight "$kind" "$set")))
  done < "$CTL/claimed/$LABEL"; echo $w
}
claim() {   # FIFO from the shared queue until this machine has 2 x SLOTS + 8 weight pending; appends to its queue
  local want=$1
  ( flock 9; w=0; full=0; : > "$CTL/new.$LABEL"; : > "$CTL/todo.rest"
    while read -r id tree kind set kic; do
      [ -n "${kic:-}" ] || continue
      x=$(weight "$kind" "$set")
      if [ "$full" = 0 ] && { [ $((w + x)) -le "$want" ] || [ "$w" = 0 ]; }; then echo "$id $tree $kind $set $kic" >> "$CTL/new.$LABEL"; w=$((w + x))
      else full=1; echo "$id $tree $kind $set $kic" >> "$CTL/todo.rest"; fi
    done < "$CTL/todo.txt"
    mv "$CTL/todo.rest" "$CTL/todo.txt" ) 9>"$CTL/lock"
  if [ -s "$CTL/new.$LABEL" ]; then
    if SSHT 60 'cat >> /root/job/queue.txt' < "$CTL/new.$LABEL"; then cat "$CTL/new.$LABEL" >> "$CTL/claimed/$LABEL"; log "claimed $(wc -l < "$CTL/new.$LABEL") jobs"
    else ( flock 9; cat "$CTL/new.$LABEL" "$CTL/todo.txt" > "$CTL/todo.new" && mv "$CTL/todo.new" "$CTL/todo.txt" ) 9>"$CTL/lock"; log "could not hand jobs to the machine"; return 1; fi
  fi
  rm -f "$CTL/new.$LABEL"
}
fails=0
pull() {   # sha256-checked copy of /root/out + done markers + logs -> $d (merged; a failed pull changes nothing)
  local want got
  want=$(SSHT 300 'cd /root && tar czf /root/live.tgz out job/done job/logs job/dispatcher.log job/setup.log 2>/dev/null; sha256sum < /root/live.tgz | cut -c1-64' 2>/dev/null | tail -1)
  rm -rf "$d/.new"
  if [ ${#want} = 64 ] && SCPT 600 "$S:/root/live.tgz" "$d/new.tgz" && got=$(sha256sum < "$d/new.tgz" | cut -c1-64) && [ "$got" = "$want" ] \
     && mkdir -p "$d/.new" && tar xzf "$d/new.tgz" -C "$d/.new" && cp -a "$d/.new/." "$d/"; then
    rm -rf "$d/new.tgz" "$d/.new"; fails=0
    log "pulled: $(ls "$d/job/done" 2>/dev/null | wc -l) jobs done here, $(wc -l < "$CTL/todo.txt") in the shared queue"
  else rm -rf "$d/new.tgz" "$d/.new"; fails=$((fails + 1)); log "pull failed ($fails in a row)"; fi
}
offc=0; lastpull=0; lastst=0
while :; do
  if [ $(( $(date +%s) - lastpull )) -ge $(( ${PULL_MIN:-3} * 60 )) ]; then pull; lastpull=$(date +%s); fi
  [ "$fails" -ge 4 ] && { log "unreachable for 4 pulls: treated as lost"; touch "$d/LOST"; exit 6; }
  [ -e "$CTL/gate_fail" ] && { log "setup test failed (gate_fail): stopping"; break; }
  if [ $(( $(date +%s) - lastst )) -ge 120 ]; then
    lastst=$(date +%s); js=$(VAST_TIMEOUT=60 V show instance "$iid" --raw 2>/dev/null)
    a=$(echo "$js" | jq -r '.actual_status // "?"' 2>/dev/null); it=$(echo "$js" | jq -r '.intended_status // "?"' 2>/dev/null)
    case "$a/$it" in running/running|"?/?"|/) offc=0;; *) offc=$((offc + 1)); log "status $a (intended $it) $offc";; esac
    [ "$offc" -ge 2 ] && { log "PREEMPTED (status $a, intended $it)"; touch "$d/PREEMPTED"; exit 6; }
  fi
  pw=$(pending_w)
  if [ "$pw" -lt $(( CM * SLOTS + CA )) ] && [ -s "$CTL/todo.txt" ] && [ "$(left_s)" -gt 1500 ]; then claim $(( CM * SLOTS + CA - pw )); fi
  if [ "$pw" = 0 ] && [ ! -s "$CTL/todo.txt" ] && [ ! -e "$CTL/hold" ]; then pull; lastpull=$(date +%s)
    nd=0; while read -r id rest; do [ -e "$d/job/done/$id" ] || nd=$((nd + 1)); done < "$CTL/claimed/$LABEL"
    [ "$nd" = 0 ] && { log "queue empty and all my jobs done and pulled"; break; }; fi
  [ "$(left_s)" -gt 900 ] || { log "job deadline: wrapping up"; break; }
  sleep 30
done
pull
SSHT 60 'touch /root/job/stop; uptime' || true
log "finished: $(ls "$d/job/done" 2>/dev/null | wc -l) jobs done on this machine"
exit 0
