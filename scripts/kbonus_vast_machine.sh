#!/bin/bash
# KBonus fleet member (copy of scripts/vast_bench.sh with periodic result pulls; docs/background_stars.md).
# Lesson from the main run: rented GPUs die mid-run. Results are pulled every PULL_MIN minutes (default 10)
# into res/results/$STAGE/<label>-<id>/live/, so a lost machine loses at most PULL_MIN of work; stars
# without a result are listed by the workflow as the retry list.
# NUM_GPUS (default 1): rent an N-GPU machine; MAX_RATE is then the whole machine's $/h. The pod spreads
# folds over all its GPUs (KR_NGPUS, scripts/pilot_pod_run.sh pipeline kbonus).
# One Vast.ai machine end to end, for benchmarks and small stages (GitHub Actions; vastai CLI set up
# with the API key; an SSH key registered; run from the repo root with branch pilot-results in ./res):
#   rent the cheapest offer of GPU type $1 (Vast query syntax, e.g. RTX_3090) that has >= MIN_CPU
#   effective CPUs, costs <= MAX_RATE $/h and declares CUDA >= 12.6; upload the code and the star list
#   $2 over SSH; run scripts/pilot_pod_run.sh (same gates as on Runpod) for at most RUN_MIN minutes of
#   searching; copy the results back (pod_batch.sh batches, run log) into res/results/$STAGE/<label>-<id>/
#   and destroy the machine. Guards: the machine destroys itself after HOURS (onstart, with its own
#   container key), and this script destroys it on every exit path (trap).
# Usage: vast_bench.sh GPU STARLIST [RANK]    env: STAGE MIN_CPU MAX_RATE RUN_MIN HOURS MODE PIPELINE POD_ENV
set -u -o pipefail
GPU=$1; LIST=$2; RANK=${3:-0}; LABEL="${KLAB:-kepler}-$STAGE-$(echo "$GPU" | tr 'A-Z_' 'a-z-')-$RANK"
V() { vastai "$@"; }
log() { echo "[$LABEL] $*"; }
q="num_gpus=${NUM_GPUS:-1} gpu_name=$GPU cpu_cores_effective>=${MIN_CPU:-16} cuda_vers>=12.6 reliability>0.97 inet_down>=${MIN_INET:-200} disk_space>=${MIN_DISK:-40} dph_total<=${MAX_RATE:-0.40} verified=true rentable=true ${EXTRA_Q:-}"
# hosts that refused SSH or uploads before (space-separated IPs; override with SKIP_IPS)
SKIP_IPS=${SKIP_IPS:-"137.175.22.196 38.34.175.110"}
# offers that never booted before (space-separated offer ids; the wrapper adds each failed one) and countries whose
# hosts could not reach MAST (kbfullA 2026-12-16: the Hong Kong machine got TLS errors from archive.stsci.edu and
# mast.stsci.edu for its whole slice; override with SKIP_GEO="")
SKIP_OFFERS=${SKIP_OFFERS:-}; SKIP_GEO=${SKIP_GEO-"China|Hong Kong"}
# KB_GB_PER_H (perf-opt; default 0 = rank by the hourly rate alone): expected download volume of this machine in GB per
# hour. Offers are then ranked by what the machine really costs per hour, rate + GB/h x the host's price per downloaded
# GB (inet_down_cost): on the normal pass the hosts' download fees were half the bill (Part B: GPU $9.70, downloads
# $10.04). A KBonus run downloads ~6-8 MB per listed source.
# INTERRUPTIBLE=1 (big run B02, approved 2026-12-17): interruptible (bid) offers; the hourly rate is our bid, set to
# min_bid x BID_MULT (default 1.3, at least +$0.01) and never above BID_MAX (default 0.15 $/h), plus disk storage.
# A machine that is outbid stops: see the preemption watch below.
INTERRUPTIBLE=${INTERRUPTIBLE:-0}; BID_MAX=${BID_MAX:-0.15}; BID_MULT=${BID_MULT:-1.3}; DISK_GB=${MIN_DISK:-40}
if [ "$INTERRUPTIBLE" = 1 ]; then q="${q/dph_total<=${MAX_RATE:-0.40}/min_bid<=$BID_MAX}"; TYPEARG="--type=bid"; else TYPEARG=""; fi
offer=$(V search offers "$q" $TYPEARG --storage "$DISK_GB" -o 'dph_total' --raw | jq -c --argjson r "$RANK" --arg skip "$SKIP_IPS" --arg skipo "$SKIP_OFFERS" --arg geo "$SKIP_GEO" \
  --argjson gbh "${KB_GB_PER_H:-0}" --argjson intr "$INTERRUPTIBLE" --argjson bmax "$BID_MAX" --argjson bmult "$BID_MULT" --argjson disk "$DISK_GB" \
  '[.[] | select((.public_ipaddr // "") as $ip | ($skip | split(" ") | index($ip)) | not)
        | select((.id | tostring) as $o | ($skipo | split(" ") | index($o)) | not)
        | select($geo == "" or ((.geolocation // "") | test($geo) | not))
        | (if $intr == 1 then ([((.min_bid // 99) * $bmult), ((.min_bid // 99) + 0.01)] | max | . * 1000 | ceil / 1000) else null end) as $bid
        | select($intr == 0 or $bid <= $bmax)
        | .bid = $bid
        | .hourly = (if $intr == 1 then $bid + ((.storage_cost // 0) * $disk / 730) else .dph_total end)
        | .rank_cost = (.hourly + ((.inet_down_cost // 0) * $gbh))]
   | sort_by(.rank_cost) | .[$r] // .[-1] // empty')   # RANK-th cheapest by real cost per hour: several machines of one type
# Machines start 20 s apart, so offers rented by earlier machines of this run are usually gone from the list
# by now and the RANK-th offer may not exist (s20k, 2026-12-15: 3 of 10 RTX 3090s found none). Then take the
# most expensive remaining offer under MAX_RATE; if it is taken meanwhile, "create failed" below reports it.
[ -n "$offer" ] || { log "no offer for: $q"; exit 2; }
oid=$(echo "$offer" | jq -r .id); rate=$(echo "$offer" | jq -r '.hourly | . * 1000 | round / 1000'); cpus=$(echo "$offer" | jq -r '.cpu_cores_effective | floor')
log "download price \$$(echo "$offer" | jq -r '.inet_down_cost // "?"')/GB (ranking volume ${KB_GB_PER_H:-0} GB/h)"
log "offer $oid: \$$rate/h, $cpus CPUs ($(echo "$offer" | jq -r .cpu_name)), $(echo "$offer" | jq -r '.cpu_ram / 1024 | floor') GB RAM, $(echo "$offer" | jq -r .geolocation)"
# The self-destroy guard must outlast setup + RUN_MIN + the last star (STAR_TIMEOUT) + copying results back,
# or the machine deletes itself with the results on it (injB, 2026-12-14: HOURS=3 < 15+150+60+20 min).
st=$(echo "${POD_ENV:-}" | grep -oE 'STAR_TIMEOUT=[0-9]+' | cut -d= -f2); st=${st:-${STAR_TIMEOUT:-3600}}
vet_min=0; echo "${POD_ENV:-}" | grep -qE '(^| )KB_VET=1( |$)' && vet_min=30   # on-machine vetting after the search
need_min=$(( 15 + ${RUN_MIN:-30} + st / 60 + 20 + vet_min ))
if [ "$(echo "${HOURS:-2} * 60 < $need_min" | bc -l)" = 1 ]; then
  log "HOURS=${HOURS:-2} is shorter than the run can take ($need_min min); raising the guard to that"
  HOURS=$(echo "scale=2; $need_min / 60" | bc -l)
fi
# self-destroy guard: retries with an HTTP failure check (review 2026-12-16: one curl -s could fail silently)
guard="(sleep $(printf %.0f "$(echo "${HOURS:-2} * 3600" | bc -l)"); for t in 1 2 3 4 5; do curl -sSf --max-time 30 -X DELETE -H \"Authorization: Bearer \$CONTAINER_API_KEY\" https://console.vast.ai/api/v0/instances/\$CONTAINER_ID/ && break; sleep 60; done) > /root/guard.log 2>&1 &"
BIDARG=""; [ "$INTERRUPTIBLE" = 1 ] && { bid=$(echo "$offer" | jq -r .bid); BIDARG="--bid_price $bid"; log "interruptible: bid \$$bid/h (min_bid \$$(echo "$offer" | jq -r .min_bid)/h), download \$$(echo "$offer" | jq -r '.inet_down_cost // 0')/GB"; }
r=$(V create instance "$oid" --image nvidia/cuda:12.6.3-devel-ubuntu24.04 --disk "$DISK_GB" --ssh --direct --label "$LABEL" --onstart-cmd "$guard" $BIDARG --raw)
iid=$(echo "$r" | jq -r '.new_contract // empty')
[ -n "$iid" ] || { log "create failed: $r"; exit 2; }
destroy() {   # retry and confirm with the provider (review 2026-12-16: failures used to be silent)
  # cost record first (safe fields only: no tokens, no onstart): rate, bid, uptime, billed traffic
  [ -n "${d:-}" ] && timeout 60 vastai show instance "$iid" --raw 2>/dev/null | jq '{id, label, gpu_name, dph_total, dph_base, min_bid,
    bid_price: (.bid_price // null), is_bid: (.is_bid // null), inet_down_cost, inet_up_cost, storage_cost, disk_space, start_date, end_date,
    duration: (.duration // null), inet_down_billed: (.inet_down_billed // null), inet_up_billed: (.inet_up_billed // null),
    actual_status, intended_status, cur_state: (.cur_state // null), geolocation}' > "$d/instance.json" 2>/dev/null
  echo "$(date -u +%FT%TZ) $iid destroy requested" >> "${d:-/tmp}/destroy.log"
  log "destroying $iid"
  for t in 1 2 3; do
    timeout 60 vastai destroy instance "$iid" -y >/dev/null 2>&1 || timeout 60 vastai destroy instance "$iid" >/dev/null 2>&1
    sleep 10
    timeout 60 vastai show instances --raw 2>/dev/null | jq -e --argjson i "$iid" 'any(.[]; .id == $i)' >/dev/null 2>&1 || { log "destroyed $iid"; return 0; }
  done
  log "WARNING: instance $iid still listed after 3 destroy attempts (the workflow's cleanup step tries again)"
}
trap destroy EXIT
echo "$(date -u +%FT%TZ),$STAGE,$LABEL,$iid,$GPU,$rate,${HOURS:-2},$(echo "$rate * ${HOURS:-2}" | bc -l | xargs printf %.3f),${BUDGET_TAG:-main},${GITHUB_SHA:-unknown},vast" >> res/ledger.csv
log "instance $iid; waiting for SSH"
S=""
for i in $(seq 90); do
  st=$(V show instance "$iid" --raw 2>/dev/null | jq -r '.actual_status // empty')
  if [ "$st" = running ]; then
    [ "${attached:-}" ] || { V attach ssh "$iid" "$(cat ~/.ssh/id_ed25519.pub)" > /dev/null 2>&1; attached=1; sleep 5; }
    url=$(V ssh-url "$iid" 2>/dev/null | tail -1)          # ssh://root@HOST:PORT
    h=$(echo "$url" | sed -E 's#ssh://([^@]+)@([^:]+):([0-9]+).*#\1@\2#'); p=$(echo "$url" | sed -E 's#.*:([0-9]+)$#\1#')
    if [ -n "$h" ] && ssh -o StrictHostKeyChecking=no -o ConnectTimeout=10 -o BatchMode=yes -p "$p" "$h" true 2>/dev/null; then S="$h"; P=$p; break; fi
  fi
  sleep 10
done
[ -n "$S" ] || { log "never reachable (status ${st:-?}; $(V ssh-url "$iid" 2>&1 | tail -1); $(ssh -o StrictHostKeyChecking=no -o ConnectTimeout=10 -o BatchMode=yes -p "${p:-22}" "${h:-x}" true 2>&1 | tail -1))"; exit 3; }
SSH() { ssh -o StrictHostKeyChecking=no -o ServerAliveInterval=30 -o BatchMode=yes -p "$P" "$S" "$@"; }
SSHT() { local t=$1; shift; timeout "$t" ssh -o StrictHostKeyChecking=no -o ServerAliveInterval=30 -o BatchMode=yes -p "$P" "$S" "$@"; }   # with a wall-clock limit
SCPT() { local t=$1; shift; timeout "$t" scp -q -o StrictHostKeyChecking=no -P "$P" "$@"; }
log "up at $S:$P after $((i * 10)) s"
# private staging per machine (review 2026-12-16: /tmp/pod.env was shared by every machine of the run); every step checked
stg=$(mktemp -d) || { log "mktemp failed"; exit 3; }
{ git archive --format=tar -o "$stg/src.tar" HEAD && cp "$LIST" "$stg/stars.txt" && tar rf "$stg/src.tar" -C "$stg" stars.txt \
  && printf '%s\n' ${POD_ENV:-} "KR_COMMIT=${GITHUB_SHA:-unknown}" > "$stg/pod.env" && tar rf "$stg/src.tar" -C "$stg" pod.env \
  && gzip -nf "$stg/src.tar"; } || { log "staging failed"; exit 3; }
SSH 'mkdir -p /root/kepler' && scp -q -o StrictHostKeyChecking=no -P "$P" "$stg/src.tar.gz" "$S:/root/src.tgz" && SSH 'cd /root/kepler && tar xzf /root/src.tgz' \
  || { log "upload failed"; exit 3; }
rm -rf "$stg"
stop_new=$(( $(date +%s) + 15 * 60 + ${RUN_MIN:-30} * 60 ))   # ~15 min of setup, then RUN_MIN of searching
SSH "cd /root/kepler && (nohup bash scripts/pilot_pod_run.sh stars.txt ${MODE:-c} ${PIPELINE:-v2} $stop_new $cpus > /root/run.log 2>&1 &); sleep 3; test -f /root/started" \
  || { log "runner did not start"; exit 3; }
t0=$(date +%s)
d=res/results/$STAGE/$LABEL-$iid; mkdir -p "$d/live"
lastpull=0; fails=0
pull() {   # every result file so far (small text files) -> $d/live; sha256-checked copy; keep the previous copy if this fails
  local want got
  want=$(SSHT 600 'cd /root/out && tar czf /root/live.tgz stars $(test -d vetres && echo vetres) $(ls -d p_* anom post variants/*/stars 2>/dev/null) 2>/dev/null; sha256sum < /root/live.tgz | cut -c1-64' 2>/dev/null | tail -1)
  if [ ${#want} = 64 ] && SCPT 600 "$S:/root/live.tgz" "$d/live/new.tgz" 2>/dev/null \
     && got=$(sha256sum < "$d/live/new.tgz" | cut -c1-64) && [ "$got" = "$want" ]; then
    tar xzf "$d/live/new.tgz" -C "$d/live" && rm -f "$d/live/new.tgz"; fails=0
    echo "$(date -u +%FT%TZ) $want" >> "$d/live/pulls.sha256"
    log "pulled $(ls "$d/live/stars" 2>/dev/null | wc -l) results (sha256 ok)$(test -d "$d/live/vetres" && echo ' + vetting')"
  else rm -f "$d/live/new.tgz"; fails=$((fails + 1)); log "pull failed or sha256 mismatch ($fails in a row)"; fi
}
# Preemption watch (interruptible machines; harmless on on-demand ones): every 2 min the provider's status; a machine
# that is no longer running (outbid -> stopped/exited/offline) twice in a row is PREEMPTED: what was pulled so far is
# kept, the machine is destroyed, and the wrapper rents a replacement for the shard's sources without a result (exit 6).
# PREEMPT_TEST_MIN (stage 1 test only): stop this machine ourselves after that many minutes of searching, as the
# provider would on an outbid, to exercise the same path.
preempted=0; offcount=0; lastst=0; tested=0
while ! SSHT 60 'test -f /root/done' 2>/dev/null; do
  [ $(( $(date +%s) - t0 )) -lt $(( (need_min - 10) * 60 )) ] || { log "timeout waiting for the run"; break; }
  if [ $(( $(date +%s) - lastpull )) -ge $(( ${PULL_MIN:-10} * 60 )) ]; then pull; lastpull=$(date +%s); fi
  if [ -n "${PREEMPT_TEST_MIN:-}" ] && [ "$tested" = 0 ] && [ $(( $(date +%s) - t0 )) -ge $(( PREEMPT_TEST_MIN * 60 )) ]; then
    pull; lastpull=$(date +%s); log "PREEMPTION TEST: stopping instance $iid now"; V stop instance "$iid" >/dev/null 2>&1; tested=1; fi
  if [ $(( $(date +%s) - lastst )) -ge 120 ]; then
    lastst=$(date +%s); js=$(timeout 60 vastai show instance "$iid" --raw 2>/dev/null)
    a=$(echo "$js" | jq -r '.actual_status // "?"' 2>/dev/null); it=$(echo "$js" | jq -r '.intended_status // "?"' 2>/dev/null)
    case "$a/$it" in running/running|"?/?"|/) offcount=0;; *) offcount=$((offcount + 1)); log "status $a (intended $it), $offcount";; esac
    [ "$offcount" -ge 2 ] && { preempted=1; log "PREEMPTED (status $a, intended $it): results pulled so far are kept; shard goes to a replacement"; break; }
  fi
  [ "$fails" -ge 3 ] && { log "machine unreachable for 3 pulls: treated as lost (results so far kept)"; preempted=1; break; }
  sleep 60
done
if [ "$preempted" = 1 ]; then
  echo "preempted $(date -u +%FT%TZ)" > "$d/PREEMPTED"; pst=preempted; echo "$pst" > "$d/pod_exit.txt"
  exit 6   # trap: cost record + destroy
fi
pull
SSHT 120 'tail -n 25 /root/run.log; grep -c . /root/stars_canon.txt; ls /root/out/stars | wc -l; nvidia-smi --query-gpu=name --format=csv,noheader' || true
mkdir -p "$d/batches"
SSHT 1200 'bash /root/kepler/scripts/pod_batch.sh' > "$d/batches.txt" || log "batching failed"
SCPT 1800 "$S:/root/out/batches/*.tgz" "$d/batches/" 2>/dev/null || log "no batches copied"
SCPT 300 "$S:/root/run.log" "$d/run.log" || true
SCPT 300 "$S:/root/stars_canon.txt" "$d/expected.txt" || true
bad=0
while read -r b size sha n; do                                   # verify every copied batch; re-copy a bad one once
  [ -n "$b" ] || continue
  if [ "$(sha256sum < "$d/batches/$b.tgz" 2>/dev/null | cut -c1-64)" != "$sha" ]; then
    SCPT 900 "$S:/root/out/batches/$b.tgz" "$d/batches/" 2>/dev/null
    [ "$(sha256sum < "$d/batches/$b.tgz" 2>/dev/null | cut -c1-64)" = "$sha" ] || { log "BATCH $b CHECKSUM MISMATCH"; bad=$((bad + 1)); }
  fi
done < "$d/batches.txt"
# big run (docs/bigrun_plan.md): push the verified results BEFORE the trap destroys the machine. RES_PUSH_HOOK is a
# command run on the GitHub runner (never on the machine), serialised with flock by the workflow.
if [ -n "${RES_PUSH_HOOK:-}" ]; then bash -c "$RES_PUSH_HOOK" || log "results push failed (kept on the runner; the workflow pushes again)"; fi
[ "$bad" = 0 ] || log "$bad batch(es) failed verification; their sources are re-listed by the workflow's retry step"
pst=$(SSHT 60 'cat /root/exit_status 2>/dev/null' || true)   # review 2026-12-16: a failed pod run used to look like success
echo "${pst:-unknown}" > "$d/pod_exit.txt"
log "done: $(ls "$d/batches" | wc -l) batches, run took $(( ($(date +%s) - t0) / 60 )) min, pod exit ${pst:-unknown}"
case "$pst" in 0) ;; *) log "POD RUN FAILED OR UNFINISHED (exit ${pst:-unknown}): see $d/run.log"; exit 4;; esac   # 4: not retried on another offer
