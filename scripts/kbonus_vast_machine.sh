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
log() { echo "[$LABEL] $*"; }
. "$(dirname "$0")/bigrun_lib.sh"   # V (every provider call is wrapped in timeout), br_mark_unconfirmed, download guard
# The stage directory exists from the start: DESTROY_UNCONFIRMED markers go there (files, so they are in the artifact and
# the stage summary / cleanup find them even if this machine's own directory was never created)
STAGE_D=res/results/$STAGE; mkdir -p "$STAGE_D"; export BR_MARK_DIR=$STAGE_D
# Self-destroy guard length (HOURS) vs what the run can take. Under the big-run spend gate (BR_GATED=1, set by
# .github/workflows/bigrun-vast.yml) HOURS is what the gate priced, so it is never raised here: the machine is not
# rented instead (review 2026-12-18: raising it silently broke the gate's worst case). Elsewhere it is raised as before.
need_min=$(br_need_min)
if [ "$(echo "${HOURS:-2} * 60 < $need_min" | bc -l)" = 1 ]; then
  if [ "${BR_GATED:-0}" = 1 ]; then log "HOURS=${HOURS:-2} is shorter than the run can take ($need_min min) and the spend gate priced HOURS: not renting"; exit 4; fi
  log "HOURS=${HOURS:-2} is shorter than the run can take ($need_min min); raising the guard to that"
  HOURS=$(echo "scale=2; $need_min / 60" | bc -l)
fi
# Job deadline (big run, review 2026-12-18): HARD_BY (epoch s) is when this script must be finished so that the
# workflow's retry list, cleanup and artifact upload (the only durable copy of the results) still run inside the job
# timeout. FINAL_MIN (default 40) is kept for the final pull, batching, copying back and the destroy. A machine whose
# whole run (15 min boot + need_min) cannot end by HARD_BY - FINAL_MIN is not rented (exit 5, not retried); a running
# one stops waiting at that point and copies back what it has.
FINAL_MIN=${FINAL_MIN:-40}; WRAP_BY=""
if [ -n "${HARD_BY:-}" ]; then
  WRAP_BY=$(( HARD_BY - FINAL_MIN * 60 ))
  [ $(( $(date +%s) + (15 + need_min) * 60 )) -le "$WRAP_BY" ] || { log "not enough job time left for a ${need_min}-min run (deadline $(date -u -d "@$WRAP_BY" +%TZ)): not renting"; exit 5; }
fi
tl() {   # a timeout of at most $1 s that also ends by HARD_BY (at least 10 s)
  local r
  [ -n "${HARD_BY:-}" ] || { echo "$1"; return; }
  r=$(( HARD_BY - $(date +%s) )); [ "$r" -ge 10 ] || r=10
  if [ "$r" -lt "$1" ]; then echo "$r"; else echo "$1"; fi
}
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
# All-in caps per offer (review 2026-12-18): HOURLY_MAX caps the whole hourly cost (bid + disk storage on interruptible
# offers; dph_total, which includes the --storage below, on on-demand ones); default BID_MAX resp. MAX_RATE.
# DL_PRICE_MAX ($/GB, optional): offers with a higher (or unknown) download price are skipped. The big-run gate sets
# both, so what it prices is what is rented.
if [ "$INTERRUPTIBLE" = 1 ]; then HOURLY_MAX=${HOURLY_MAX:-$BID_MAX}; else HOURLY_MAX=${HOURLY_MAX:-${MAX_RATE:-0.40}}; fi
DL_PRICE_MAX=${DL_PRICE_MAX:-}
if [ "$INTERRUPTIBLE" = 1 ]; then q="${q/dph_total<=${MAX_RATE:-0.40}/min_bid<=$BID_MAX}"; TYPEARG="--type=bid"; else TYPEARG=""; fi
offer=$(V search offers "$q" $TYPEARG --storage "$DISK_GB" -o 'dph_total' --raw | jq -c --argjson r "$RANK" --arg skip "$SKIP_IPS" --arg skipo "$SKIP_OFFERS" --arg geo "$SKIP_GEO" \
  --argjson gbh "${KB_GB_PER_H:-0}" --argjson intr "$INTERRUPTIBLE" --argjson bmax "$BID_MAX" --argjson bmult "$BID_MULT" --argjson disk "$DISK_GB" \
  --argjson hmax "$HOURLY_MAX" --argjson dlmax "${DL_PRICE_MAX:-null}" \
  '[.[] | select((.public_ipaddr // "") as $ip | ($skip | split(" ") | index($ip)) | not)
        | select((.id | tostring) as $o | ($skipo | split(" ") | index($o)) | not)
        | select($geo == "" or ((.geolocation // "") | test($geo) | not))
        | (if $intr == 1 then ([((.min_bid // 99) * $bmult), ((.min_bid // 99) + 0.01)] | max | . * 1000 | ceil / 1000) else null end) as $bid
        | select($intr == 0 or $bid <= $bmax)
        | .bid = $bid
        | .hourly = (if $intr == 1 then $bid + ((.storage_cost // 0) * $disk / 730) else .dph_total end)
        | select(.hourly <= $hmax)
        | select($dlmax == null or ((.inet_down_cost // 99) <= $dlmax))
        | .rank_cost = (.hourly + ((.inet_down_cost // 0) * $gbh))]
   | sort_by(.rank_cost) | .[$r] // .[-1] // empty')   # RANK-th cheapest by real cost per hour: several machines of one type
# Machines start 20 s apart, so offers rented by earlier machines of this run are usually gone from the list
# by now and the RANK-th offer may not exist (s20k, 2026-12-15: 3 of 10 RTX 3090s found none). Then take the
# most expensive remaining offer under MAX_RATE; if it is taken meanwhile, "create failed" below reports it.
[ -n "$offer" ] || { log "no offer for: $q"; exit 2; }
oid=$(echo "$offer" | jq -r .id); rate=$(echo "$offer" | jq -r '.hourly | . * 1000 | round / 1000'); cpus=$(echo "$offer" | jq -r '.cpu_cores_effective | floor')
log "download price \$$(echo "$offer" | jq -r '.inet_down_cost // "?"')/GB (ranking volume ${KB_GB_PER_H:-0} GB/h)"
log "offer $oid: \$$rate/h, $cpus CPUs ($(echo "$offer" | jq -r .cpu_name)), $(echo "$offer" | jq -r '.cpu_ram / 1024 | floor') GB RAM, $(echo "$offer" | jq -r .geolocation)"
# (HOURS was checked against the run's length, br_need_min, at the top of this script.)
# self-destroy guard: retries with an HTTP failure check (review 2026-12-16: one curl -s could fail silently)
guard="(sleep $(printf %.0f "$(echo "${HOURS:-2} * 3600" | bc -l)"); for t in 1 2 3 4 5; do curl -sSf --max-time 30 -X DELETE -H \"Authorization: Bearer \$CONTAINER_API_KEY\" https://console.vast.ai/api/v0/instances/\$CONTAINER_ID/ && break; sleep 60; done) > /root/guard.log 2>&1 &"
BIDARG=""; [ "$INTERRUPTIBLE" = 1 ] && { bid=$(echo "$offer" | jq -r .bid); BIDARG="--bid_price $bid"; log "interruptible: bid \$$bid/h (min_bid \$$(echo "$offer" | jq -r .min_bid)/h), download \$$(echo "$offer" | jq -r '.inet_down_cost // 0')/GB"; }
r=$(V create instance "$oid" --image nvidia/cuda:12.6.3-devel-ubuntu24.04 --disk "$DISK_GB" --ssh --direct --label "$LABEL" --onstart-cmd "$guard" $BIDARG --raw)
iid=$(echo "$r" | jq -r '.new_contract // empty')
[ -n "$iid" ] || { log "create failed: $r"; exit 2; }
instance_listed() {   # 0 = listed, 1 = confirmed absent, 2 = could not read the provider's list (never "absent")
  local js
  js=$(VAST_TIMEOUT=45 V show instances --raw 2>/dev/null) || return 2
  echo "$js" | jq -e 'type == "array"' >/dev/null 2>&1 || return 2
  if echo "$js" | jq -e --argjson i "$iid" 'any(.[]; .id == $i)' >/dev/null 2>&1; then return 0; fi
  return 1
}
destroy() {   # retry and confirm with the provider (review 2026-12-16: failures used to be silent)
  # Bounded (review 2026-12-18): every call has a timeout and the whole loop a budget (DESTROY_BUDGET s, default 240), so a
  # hung provider cannot eat the job's remaining time; when it ends unconfirmed the marker is LOUD and the workflow's
  # cleanup steps (which read the markers) keep trying.
  local t0d=$(date +%s) bud=${DESTROY_BUDGET:-240}
  # cost record first (safe fields only: no tokens, no onstart): rate, bid, uptime, billed traffic
  [ -n "${d:-}" ] && VAST_TIMEOUT=45 V show instance "$iid" --raw 2>/dev/null | jq '{id, label, gpu_name, dph_total, dph_base, min_bid,
    bid_price: (.bid_price // null), is_bid: (.is_bid // null), inet_down_cost, inet_up_cost, storage_cost, disk_space, start_date, end_date,
    duration: (.duration // null), inet_down_billed: (.inet_down_billed // null), inet_up_billed: (.inet_up_billed // null),
    actual_status, intended_status, cur_state: (.cur_state // null), geolocation}' > "$d/instance.json" 2>/dev/null
  echo "$(date -u +%FT%TZ) $iid destroy requested" >> "${d:-$STAGE_D}/destroy.log"
  log "destroying $iid"
  # absence is confirmed only from a successful read of the instance list (review 2026-12-18: a failed read -- network or
  # API error, empty or non-JSON output -- used to count as "destroyed")
  local t rc=2
  for t in 1 2 3; do
    [ $(( $(date +%s) - t0d )) -lt "$bud" ] || { log "destroy budget (${bud}s) used up"; break; }
    VAST_TIMEOUT=45 V destroy instance "$iid" -y >/dev/null 2>&1 || VAST_TIMEOUT=45 V destroy instance "$iid" >/dev/null 2>&1
    sleep 10
    instance_listed; rc=$?
    [ "$rc" = 1 ] && { log "destroyed $iid (confirmed absent from the instance list)"; return 0; }
    [ "$rc" = 2 ] && log "could not read the instance list to confirm destroying $iid (attempt $t)"
  done
  if [ "$rc" = 2 ]; then log "WARNING: destroy of $iid UNCONFIRMED: the instance list could not be read (the workflow's cleanup step tries again)"
  else log "WARNING: instance $iid still listed after the destroy attempts (the workflow's cleanup step tries again)"; fi
  br_mark_unconfirmed "$LABEL" "$iid" "destroy unconfirmed (list read rc $rc)"
  return 1
}
trap destroy EXIT
echo "$(date -u +%FT%TZ),$STAGE,$LABEL,$iid,$GPU,$rate,${HOURS:-2},$(echo "$rate * ${HOURS:-2}" | bc -l | xargs printf %.3f),${BUDGET_TAG:-main},${GITHUB_SHA:-unknown},vast" >> res/ledger.csv
log "instance $iid; waiting for SSH"
S=""
for i in $(seq "${BOOT_TRIES:-90}"); do
  [ -z "$WRAP_BY" ] || [ "$(date +%s)" -lt "$WRAP_BY" ] || { log "job deadline reached while waiting for the machine"; break; }
  st=$(V show instance "$iid" --raw 2>/dev/null | jq -r '.actual_status // empty')
  if [ "$st" = running ]; then
    [ "${attached:-}" ] || { V attach ssh "$iid" "$(cat ~/.ssh/id_ed25519.pub)" > /dev/null 2>&1; attached=1; sleep 5; }
    url=$(V ssh-url "$iid" 2>/dev/null | tail -1)          # ssh://root@HOST:PORT
    h=$(echo "$url" | sed -E 's#ssh://([^@]+)@([^:]+):([0-9]+).*#\1@\2#'); p=$(echo "$url" | sed -E 's#.*:([0-9]+)$#\1#')
    if [ -n "$h" ] && timeout 30 ssh -o StrictHostKeyChecking=no -o ConnectTimeout=10 -o BatchMode=yes -p "$p" "$h" true 2>/dev/null; then S="$h"; P=$p; break; fi
  fi
  sleep 10
done
[ -n "$S" ] || { log "never reachable (status ${st:-?}; $(V ssh-url "$iid" 2>&1 | tail -1); $(timeout 30 ssh -o StrictHostKeyChecking=no -o ConnectTimeout=10 -o BatchMode=yes -p "${p:-22}" "${h:-x}" true 2>&1 | tail -1))"; exit 3; }
SSH() { timeout "$(tl 300)" ssh -o StrictHostKeyChecking=no -o ConnectTimeout=20 -o ServerAliveInterval=30 -o BatchMode=yes -p "$P" "$S" "$@"; }   # never unbounded
SSHT() { local t=$1; shift; timeout "$t" ssh -o ConnectTimeout=20 -o StrictHostKeyChecking=no -o ServerAliveInterval=30 -o BatchMode=yes -p "$P" "$S" "$@"; }   # with a wall-clock limit
SCPT() { local t=$1; shift; timeout "$t" scp -q -o StrictHostKeyChecking=no -P "$P" "$@"; }
log "up at $S:$P after $((i * 10)) s"
# private staging per machine (review 2026-12-16: /tmp/pod.env was shared by every machine of the run); every step checked
stg=$(mktemp -d) || { log "mktemp failed"; exit 3; }
{ git archive --format=tar -o "$stg/src.tar" HEAD && cp "$LIST" "$stg/stars.txt" && tar rf "$stg/src.tar" -C "$stg" stars.txt \
  && printf '%s\n' ${POD_ENV:-} "KR_COMMIT=${GITHUB_SHA:-unknown}" > "$stg/pod.env" && tar rf "$stg/src.tar" -C "$stg" pod.env \
  && { [ -z "${STAGE_EXTRA:-}" ] || ( for x in $STAGE_EXTRA; do cp "$x" "$stg/" && tar rf "$stg/src.tar" -C "$stg" "$(basename "$x")" || exit 1; done ); } \
  && gzip -nf "$stg/src.tar"; } || { log "staging failed"; exit 3; }
SSH 'mkdir -p /root/kepler' && SCPT "$(tl 600)" "$stg/src.tar.gz" "$S:/root/src.tgz" && SSH 'cd /root/kepler && tar xzf /root/src.tgz' \
  || { log "upload failed"; exit 3; }
rm -rf "$stg"
stop_new=$(( $(date +%s) + 15 * 60 + ${RUN_MIN:-30} * 60 ))   # ~15 min of setup, then RUN_MIN of searching
if [ -n "$WRAP_BY" ]; then   # no star may start that cannot finish (STAR_TIMEOUT) before the job deadline's wrap-up
  st=$(echo "${POD_ENV:-}" | grep -oE 'STAR_TIMEOUT=[0-9]+' | cut -d= -f2); st=${st:-${STAR_TIMEOUT:-3600}}
  [ "$stop_new" -le $(( WRAP_BY - st )) ] || stop_new=$(( WRAP_BY - st ))
fi
SSH "cd /root/kepler && (nohup bash scripts/pilot_pod_run.sh stars.txt ${MODE:-c} ${PIPELINE:-v2} $stop_new $cpus > /root/run.log 2>&1 &); sleep 3; test -f /root/started" \
  || { log "runner did not start"; exit 3; }
t0=$(date +%s)
d=res/results/$STAGE/$LABEL-$iid; mkdir -p "$d/live"
lastpull=0; fails=0
pull() {   # every result file so far (small text files) -> $d/live; sha256-checked copy; keep the previous copy if this fails
  local want got
  want=$(SSHT "$(tl 600)" 'cd /root/out && tar czf /root/live.tgz stars $(test -d vetres && echo vetres) $(ls -d p_* anom post variants/*/stars 2>/dev/null) 2>/dev/null; sha256sum < /root/live.tgz | cut -c1-64' 2>/dev/null | tail -1)
  # extracted into a scratch dir first and merged only if tar succeeds, so a failed extraction adds no partial files
  rm -rf "$d/live/.new"
  if [ ${#want} = 64 ] && SCPT "$(tl 600)" "$S:/root/live.tgz" "$d/live/new.tgz" 2>/dev/null \
     && got=$(sha256sum < "$d/live/new.tgz" | cut -c1-64) && [ "$got" = "$want" ] \
     && mkdir -p "$d/live/.new" && tar xzf "$d/live/new.tgz" -C "$d/live/.new" && cp -a "$d/live/.new/." "$d/live/"; then
    rm -rf "$d/live/new.tgz" "$d/live/.new"; fails=0
    echo "$(date -u +%FT%TZ) $want" >> "$d/live/pulls.sha256"
    log "pulled $(ls "$d/live/stars" 2>/dev/null | wc -l) results (sha256 ok)$(test -d "$d/live/vetres" && echo ' + vetting')"
  else rm -rf "$d/live/new.tgz" "$d/live/.new"; fails=$((fails + 1)); log "pull failed, sha256 mismatch or extraction failed ($fails in a row)"; fi
}
# Preemption watch (interruptible machines; harmless on on-demand ones): every 2 min the provider's status; a machine
# that is no longer running (outbid -> stopped/exited/offline) twice in a row is PREEMPTED: what was pulled so far is
# kept, the machine is destroyed, and the wrapper rents a replacement for the shard's sources without a result (exit 6).
# PREEMPT_TEST_MIN (stage 1 test only): stop this machine ourselves after that many minutes of searching, as the
# provider would on an outbid, to exercise the same path.
preempted=0; offcount=0; lastst=0; tested=0; dlstop=0
dlprice=$(echo "$offer" | jq -r '.inet_down_cost // 0')   # $/GB of this offer (the gate filtered it by DL_PRICE_MAX)
while ! SSHT 60 'test -f /root/done' 2>/dev/null; do
  [ $(( $(date +%s) - t0 )) -lt $(( (need_min - 10) * 60 )) ] || { log "timeout waiting for the run"; break; }
  [ -z "$WRAP_BY" ] || [ "$(date +%s)" -lt "$WRAP_BY" ] || { log "job deadline: wrapping up now (copying back what is done)"; break; }
  if [ $(( $(date +%s) - lastpull )) -ge $(( ${PULL_MIN:-10} * 60 )) ]; then pull; lastpull=$(date +%s); fi
  if [ -n "${PREEMPT_TEST_MIN:-}" ] && [ "$tested" = 0 ] && [ $(( $(date +%s) - t0 )) -ge $(( PREEMPT_TEST_MIN * 60 )) ]; then
    pull; lastpull=$(date +%s); log "PREEMPTION TEST: stopping instance $iid now"; V stop instance "$iid" >/dev/null 2>&1; tested=1; fi
  if [ $(( $(date +%s) - lastst )) -ge 120 ]; then
    lastst=$(date +%s); js=$(VAST_TIMEOUT=60 V show instance "$iid" --raw 2>/dev/null)
    a=$(echo "$js" | jq -r '.actual_status // "?"' 2>/dev/null); it=$(echo "$js" | jq -r '.intended_status // "?"' 2>/dev/null)
    case "$a/$it" in running/running|"?/?"|/) offcount=0;; *) offcount=$((offcount + 1)); log "status $a (intended $it), $offcount";; esac
    [ "$offcount" -ge 2 ] && { preempted=1; log "PREEMPTED (status $a, intended $it): results pulled so far are kept; shard goes to a replacement"; break; }
    # Download guard: Vast cannot hard-cap download traffic, so it is measured here every 2 min (the instance record's
    # inet_down_billed and the machine's own received bytes) and the machine is stopped EARLY once its share of the
    # download budget (DL_SHARE_USD, set by the spend gate) is spent. What was searched so far is copied back; the
    # sources without a result go to the retry list. The offer's own download price is what is multiplied.
    if [ -n "${DL_SHARE_USD:-}" ]; then
      rx=$(SSHT 30 "awk 'NR>2 && \$1 !~ /^lo:/ {sub(/^[^:]*:/, \"\"); r+=\$1} END{printf \"%d\", r}' /proc/net/dev" 2>/dev/null | tail -1)
      used=$(br_dl_used_gb "$js" "$rx"); echo "$(date -u +%FT%TZ) used_gb=$used price=$dlprice share=$DL_SHARE_USD" >> "$d/dl_watch.txt"
      if br_dl_over "$used" "$dlprice" "$DL_SHARE_USD"; then
        log "DOWNLOAD GUARD: ${used} GB x \$$dlprice/GB exceeds this machine's share \$$DL_SHARE_USD of the download budget: stopping it early"
        echo "$(date -u +%FT%TZ) ${used}GB x $dlprice > $DL_SHARE_USD" > "$d/DL_GUARD"; dlstop=1; break
      fi
    fi
  fi
  [ "$fails" -ge 3 ] && { log "machine unreachable for 3 pulls: treated as lost (results so far kept)"; preempted=1; break; }
  sleep 60
done
if [ "$preempted" = 1 ]; then
  echo "preempted $(date -u +%FT%TZ)" > "$d/PREEMPTED"; pst=preempted; echo "$pst" > "$d/pod_exit.txt"
  exit 6   # trap: cost record + destroy
fi
pull
SSHT "$(tl 120)" 'tail -n 25 /root/run.log; grep -c . /root/stars_canon.txt; ls /root/out/stars | wc -l; nvidia-smi --query-gpu=name --format=csv,noheader' || true
mkdir -p "$d/batches"
SSHT "$(tl 1200)" 'bash /root/kepler/scripts/pod_batch.sh' > "$d/batches.txt" || log "batching failed"
SCPT "$(tl 1800)" "$S:/root/out/batches/*.tgz" "$d/batches/" 2>/dev/null || log "no batches copied"
SCPT "$(tl 300)" "$S:/root/run.log" "$d/run.log" || true
SCPT "$(tl 300)" "$S:/root/stars_canon.txt" "$d/expected.txt" || true
bad=0
while read -r b size sha n; do                                   # verify every copied batch; re-copy a bad one once
  [ -n "$b" ] || continue
  if [ "$(sha256sum < "$d/batches/$b.tgz" 2>/dev/null | cut -c1-64)" != "$sha" ]; then
    SCPT "$(tl 900)" "$S:/root/out/batches/$b.tgz" "$d/batches/" 2>/dev/null
    [ "$(sha256sum < "$d/batches/$b.tgz" 2>/dev/null | cut -c1-64)" = "$sha" ] || { log "BATCH $b CHECKSUM MISMATCH"; bad=$((bad + 1)); }
  fi
done < "$d/batches.txt"
# Quarantine (review 2026-12-18): an archive that is not listed in batches.txt or still fails its checksum after the
# re-copy leaves batches/ (kept in quarantine/ for forensics), so nothing downstream can count its partial contents.
br_verified_batches "$d" > "$d/batches.verified"
for t in "$d"/batches/*.tgz; do
  [ -e "$t" ] || continue
  grep -qxF "$t" "$d/batches.verified" && continue
  mkdir -p "$d/quarantine" && mv -f "$t" "$d/quarantine/" && log "quarantined $(basename "$t") (not listed in batches.txt or checksum mismatch)"
done
# big run (docs/bigrun_plan.md): push the verified results BEFORE the trap destroys the machine. RES_PUSH_HOOK is a
# command run on the GitHub runner (never on the machine), serialised with flock by the workflow. bigrun-vast.yml does
# NOT set it (permissions: contents: read, no write token anywhere): there the results' durable copy is the run's
# artifact, and the job deadline (HARD_BY above) makes sure the artifact step always gets to run.
if [ -n "${RES_PUSH_HOOK:-}" ]; then bash -c "$RES_PUSH_HOOK" || log "results push failed (kept on the runner; the workflow pushes again)"; fi
[ "$bad" = 0 ] || log "$bad batch(es) failed verification; their sources are re-listed by the workflow's retry step"
pst=$(SSHT "$(tl 60)" 'cat /root/exit_status 2>/dev/null' || true)   # review 2026-12-16: a failed pod run used to look like success
echo "${pst:-unknown}" > "$d/pod_exit.txt"
log "done: $(ls "$d/batches" | wc -l) verified batches ($(ls "$d/quarantine" 2>/dev/null | wc -l) quarantined), run took $(( ($(date +%s) - t0) / 60 )) min, pod exit ${pst:-unknown}"
case "$pst" in 0) ;; *) log "POD RUN FAILED OR UNFINISHED (exit ${pst:-unknown}): see $d/run.log"; exit 4;; esac   # 4: not retried on another offer
