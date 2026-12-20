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
q="num_gpus=${NUM_GPUS:-1} gpu_name=$GPU cpu_cores_effective>=${MIN_CPU:-16} cuda_vers>=12.6 reliability>0.97 inet_down>=${MIN_INET:-200} disk_space>=${MIN_DISK:-40} dph_total<=${MAX_RATE:-0.40} verified=true rentable=true"
# hosts that refused SSH or uploads before (space-separated IPs; override with SKIP_IPS)
SKIP_IPS=${SKIP_IPS:-"137.175.22.196 38.34.175.110"}
# KB_GB_PER_H (default 0 = rank by the hourly rate alone, as before): expected download volume of this machine in
# GB per hour. Offers are then ranked by what the machine really costs per hour, rate + GB/h x the host's price
# per downloaded GB (inet_down_cost): on the normal pass the hosts' download fees were half the bill (Part B:
# GPU $9.70, downloads $10.04), because the cheapest hourly rates often came with $0.01-0.03 per GB.
# A KBonus run downloads ~6-8 MB per listed source: ~2,500 listed sources/h on one RTX 3090 is ~18 GB/h.
offer=$(V search offers "$q" -o 'dph_total' --raw | jq -c --argjson r "$RANK" --arg skip "$SKIP_IPS" --argjson gbh "${KB_GB_PER_H:-0}" \
  '[.[] | select((.public_ipaddr // "") as $ip | ($skip | split(" ") | index($ip)) | not)]
   | (if $gbh > 0 then sort_by(.dph_total + ((.inet_down_cost // 0) * $gbh)) else . end) | .[$r] // .[-1] // empty')   # RANK-th cheapest: several machines of one type
# Machines start 20 s apart, so offers rented by earlier machines of this run are usually gone from the list
# by now and the RANK-th offer may not exist (s20k, 2026-12-15: 3 of 10 RTX 3090s found none). Then take the
# most expensive remaining offer under MAX_RATE; if it is taken meanwhile, "create failed" below reports it.
[ -n "$offer" ] || { log "no offer for: $q"; exit 2; }
oid=$(echo "$offer" | jq -r .id); rate=$(echo "$offer" | jq -r '.dph_total | . * 1000 | round / 1000'); cpus=$(echo "$offer" | jq -r '.cpu_cores_effective | floor')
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
r=$(V create instance "$oid" --image nvidia/cuda:12.6.3-devel-ubuntu24.04 --disk 40 --ssh --direct --label "$LABEL" --onstart-cmd "$guard" --raw)
iid=$(echo "$r" | jq -r '.new_contract // empty')
[ -n "$iid" ] || { log "create failed: $r"; exit 2; }
destroy() {   # retry and confirm with the provider (review 2026-12-16: failures used to be silent)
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
pull() {   # every result file so far (small text files) -> $d/live/stars; keep the previous copy if this fails
  if SSHT 600 'cd /root/out && tar czf - stars $(test -d vetres && echo vetres) $(ls -d variants/*/stars 2>/dev/null) 2>/dev/null' > "$d/live/new.tgz" 2>/dev/null && tar tzf "$d/live/new.tgz" >/dev/null 2>&1; then
    tar xzf "$d/live/new.tgz" -C "$d/live" && rm -f "$d/live/new.tgz"; fails=0
    log "pulled $(ls "$d/live/stars" 2>/dev/null | wc -l) results$(for v in "$d"/live/variants/*/stars; do [ -d "$v" ] && printf ' + %s %s' "$(basename "$(dirname "$v")")" "$(ls "$v" | wc -l)"; done)$(test -d "$d/live/vetres" && echo ' + vetting')"
  else rm -f "$d/live/new.tgz"; fails=$((fails + 1)); log "pull failed ($fails in a row)"; fi
}
while ! SSHT 60 'test -f /root/done' 2>/dev/null; do
  [ $(( $(date +%s) - t0 )) -lt $(( (need_min - 10) * 60 )) ] || { log "timeout waiting for the run"; break; }
  if [ $(( $(date +%s) - lastpull )) -ge $(( ${PULL_MIN:-10} * 60 )) ]; then pull; lastpull=$(date +%s); fi
  [ "$fails" -ge 6 ] && { log "machine unreachable for 6 pulls: giving up on it (results so far kept)"; break; }
  sleep 60
done
pull
SSHT 120 'tail -n 25 /root/run.log; grep -c . /root/stars_canon.txt; ls /root/out/stars | wc -l; nvidia-smi --query-gpu=name --format=csv,noheader' || true
mkdir -p "$d/batches"
SSHT 1200 'bash /root/kepler/scripts/pod_batch.sh' > "$d/batches.txt" || log "batching failed"
SCPT 1800 "$S:/root/out/batches/*.tgz" "$d/batches/" 2>/dev/null || log "no batches copied"
SCPT 300 "$S:/root/run.log" "$d/run.log" || true
SCPT 300 "$S:/root/stars_canon.txt" "$d/expected.txt" || true
while read -r b size sha n; do                                   # verify every copied batch
  [ -n "$b" ] || continue
  [ "$(sha256sum < "$d/batches/$b.tgz" 2>/dev/null | cut -c1-64)" = "$sha" ] || log "BATCH $b CHECKSUM MISMATCH"
done < "$d/batches.txt"
pst=$(SSHT 60 'cat /root/exit_status 2>/dev/null' || true)   # review 2026-12-16: a failed pod run used to look like success
echo "${pst:-unknown}" > "$d/pod_exit.txt"
log "done: $(ls "$d/batches" | wc -l) batches, run took $(( ($(date +%s) - t0) / 60 )) min, pod exit ${pst:-unknown}"
case "$pst" in 0) ;; *) log "POD RUN FAILED OR UNFINISHED (exit ${pst:-unknown}): see $d/run.log"; exit 4;; esac   # 4: not retried on another offer
