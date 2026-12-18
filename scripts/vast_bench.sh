#!/bin/bash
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
q="num_gpus=1 gpu_name=$GPU cpu_cores_effective>=${MIN_CPU:-16} cuda_vers>=12.6 reliability>0.97 inet_down>=200 disk_space>=40 dph_total<=${MAX_RATE:-0.40} verified=true rentable=true ${EXTRA_Q:-}"
# hosts that refused SSH or uploads before (space-separated IPs; override with SKIP_IPS)
SKIP_IPS=${SKIP_IPS:-"137.175.22.196 38.34.175.110"}
# countries whose hosts could not reach GitHub/apt (main08: China) or MAST (kbfullA: Hong Kong); override with SKIP_GEO=""
SKIP_GEO=${SKIP_GEO-"China|Hong Kong|, CN$|, HK$"}
offer=$(V search offers "$q" -o 'dph_total' --raw | jq -c --argjson r "$RANK" --arg skip "$SKIP_IPS" --arg geo "$SKIP_GEO" \
  '[.[] | select((.public_ipaddr // "") as $ip | ($skip | split(" ") | index($ip)) | not)
       | select($geo == "" or ((.geolocation // "") | test($geo) | not))] | .[$r] // .[-1] // empty')
# no hosts in mainland China: main08 (2026-12-16) lost 2 machines there that could not reach GitHub or apt   # RANK-th cheapest: several machines of one type
# Machines start 20 s apart, so offers rented by earlier machines of this run are usually gone from the list
# by now and the RANK-th offer may not exist (s20k, 2026-12-15: 3 of 10 RTX 3090s found none). Then take the
# most expensive remaining offer under MAX_RATE; if it is taken meanwhile, "create failed" below reports it.
[ -n "$offer" ] || { log "no offer for: $q"; exit 2; }
oid=$(echo "$offer" | jq -r .id); rate=$(echo "$offer" | jq -r '.dph_total | . * 1000 | round / 1000'); cpus=$(echo "$offer" | jq -r '.cpu_cores_effective | floor')
log "offer $oid: \$$rate/h, $cpus CPUs ($(echo "$offer" | jq -r .cpu_name)), $(echo "$offer" | jq -r '.cpu_ram / 1024 | floor') GB RAM, $(echo "$offer" | jq -r .geolocation)"
# The self-destroy guard must outlast setup + RUN_MIN + the last star (STAR_TIMEOUT) + copying results back,
# or the machine deletes itself with the results on it (injB, 2026-12-14: HOURS=3 < 15+150+60+20 min).
st=$(echo "${POD_ENV:-}" | grep -oE 'STAR_TIMEOUT=[0-9]+' | cut -d= -f2); st=${st:-${STAR_TIMEOUT:-3600}}
need_min=$(( 15 + ${RUN_MIN:-30} + st / 60 + 20 ))
if [ "$(echo "${HOURS:-2} * 60 < $need_min" | bc -l)" = 1 ]; then
  log "HOURS=${HOURS:-2} is shorter than the run can take ($need_min min); raising the guard to that"
  HOURS=$(echo "scale=2; $need_min / 60" | bc -l)
fi
guard="(sleep $(printf %.0f "$(echo "${HOURS:-2} * 3600" | bc -l)"); curl -s -X DELETE -H \"Authorization: Bearer \$CONTAINER_API_KEY\" https://console.vast.ai/api/v0/instances/\$CONTAINER_ID/) > /root/guard.log 2>&1 &"
r=$(V create instance "$oid" --image nvidia/cuda:12.6.3-devel-ubuntu24.04 --disk 40 --ssh --direct --label "$LABEL" --onstart-cmd "$guard" --raw)
iid=$(echo "$r" | jq -r '.new_contract // empty')
[ -n "$iid" ] || { log "create failed: $r"; exit 2; }
trap 'log "destroying $iid"; V destroy instance "$iid" -y >/dev/null 2>&1 || V destroy instance "$iid" >/dev/null 2>&1' EXIT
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
log "up at $S:$P after $((i * 10)) s"
git archive --format=tar -o /tmp/$LABEL.tar HEAD && cp "$LIST" /tmp/$LABEL.stars && tar rf /tmp/$LABEL.tar --transform 's,.*,stars.txt,' /tmp/$LABEL.stars
printf '%s\n' ${POD_ENV:-} "KR_COMMIT=${GITHUB_SHA:-unknown}" > /tmp/pod.env && tar rf /tmp/$LABEL.tar -C /tmp pod.env && gzip -nf /tmp/$LABEL.tar
SSH 'mkdir -p /root/kepler' && scp -q -o StrictHostKeyChecking=no -P "$P" /tmp/$LABEL.tar.gz "$S:/root/src.tgz" && SSH 'cd /root/kepler && tar xzf /root/src.tgz' \
  || { log "upload failed"; exit 3; }
stop_new=$(( $(date +%s) + 15 * 60 + ${RUN_MIN:-30} * 60 ))   # ~15 min of setup, then RUN_MIN of searching
SSH "cd /root/kepler && (nohup bash scripts/pilot_pod_run.sh stars.txt ${MODE:-c} ${PIPELINE:-v2} $stop_new $cpus > /root/run.log 2>&1 &); sleep 3; test -f /root/started" \
  || { log "runner did not start"; exit 3; }
t0=$(date +%s)
# Save as you go (main06 on Runpod, 2026-12-15: 20,000 stars lost because nothing was copied off the
# machines before they were deleted). Every COLLECT_MIN minutes, and once more at the end: pack the
# finished stars into batches on the machine (pod_batch.sh; a batch never changes once written), copy the
# new ones into a scratch folder, check each against its sha256, move it into res/results and push to
# pilot-results. The machine is destroyed (trap) only after the final collection; stars without a saved
# result are then listed in missing.txt (the retry list). If the push fails, the workflow keeps res/ as an
# artifact. The job itself stops at 360 min (JOB_DEADLINE, set by the workflow): the wait ends 20 min before.
d=res/results/$STAGE/$LABEL-$iid; tmpd=/tmp/$LABEL-dl; mkdir -p "$d/batches" "$tmpd"
source scripts/res_git.sh
collect() {   # $1: periodic | final; returns 1 if any batch could not be copied and checked
  local b size sha n bad=0
  SSH 'bash /root/kepler/scripts/pod_batch.sh' > "$tmpd/batches.txt" 2>/dev/null || { log "batching failed ($1)"; return 1; }
  while read -r b size sha n; do
    [ -n "$b" ] || continue
    [ -f "$d/batches/$b.tgz" ] && [ "$(sha256sum < "$d/batches/$b.tgz" | cut -c1-64)" = "$sha" ] && continue   # saved earlier
    if scp -q -o StrictHostKeyChecking=no -P "$P" "$S:/root/out/batches/$b.tgz" "$tmpd/$b.tgz" \
       && [ "$(sha256sum < "$tmpd/$b.tgz" | cut -c1-64)" = "$sha" ]; then
      mv -f "$tmpd/$b.tgz" "$d/batches/$b.tgz"; log "saved $b: $n stars"
    else log "BATCH $b not copied or CHECKSUM MISMATCH ($1)"; bad=1; fi
  done < "$tmpd/batches.txt"
  cp "$tmpd/batches.txt" "$d/batches.txt"
  [ -s "$d/expected.txt" ] || scp -q -o StrictHostKeyChecking=no -P "$P" "$S:/root/stars_canon.txt" "$d/expected.txt" 2>/dev/null || rm -f "$d/expected.txt"
  SSH 'tail -c 40000 /root/run.log' > "$tmpd/run.log" 2>/dev/null && mv -f "$tmpd/run.log" "$d/run.log"
  if [ -s "$d/expected.txt" ]; then
    for t in "$d"/batches/*.tgz; do [ -e "$t" ] && tar tzf "$t"; done | sed -n 's,^stars/\([0-9]*\)\.txt$,\1,p' | sort -u > "$tmpd/got"
    sort -u "$d/expected.txt" | comm -23 - "$tmpd/got" > "$d/missing.txt"
    log "$1: $(wc -l < "$tmpd/got") stars saved, $(wc -l < "$d/missing.txt") not yet"
  fi
  ( flock 9; res_push "vast $STAGE $LABEL $1 $(date -u +%FT%TZ)" >/dev/null ) 9> /tmp/res.lock || log "push failed ($1); the workflow artifact keeps the files"
  return $bad
}
deadline=$(( t0 + (need_min - 10) * 60 ))
[ -z "${JOB_DEADLINE:-}" ] || [ $(( JOB_DEADLINE - 20 * 60 )) -ge "$deadline" ] || deadline=$(( JOB_DEADLINE - 20 * 60 ))
last=$t0
while ! SSH 'test -f /root/done' 2>/dev/null; do
  [ "$(date +%s)" -lt "$deadline" ] || { log "timeout waiting for the run; collecting what is done"; break; }
  if [ $(( $(date +%s) - last )) -ge $(( ${COLLECT_MIN:-15} * 60 )) ]; then collect periodic; last=$(date +%s); fi
  sleep 60
done
SSH 'tail -n 25 /root/run.log; grep -c . /root/stars_canon.txt; ls /root/out/stars | wc -l; nvidia-smi --query-gpu=name --format=csv,noheader' || true
SSH 'pkill -f pilot_pod_run.sh; pkill -f xargs' 2>/dev/null || true   # nothing new starts while the last batch is packed
for k in 1 2 3; do collect final && break; log "final collection incomplete (try $k of 3)"; sleep 30; done
# a machine whose runner failed during setup (no network, apt, build) searched nothing: exit 3 so that
# vast_machine.sh rents a replacement for its share (main08 lost 2 shares this way)
if [ "$(ls "$d/batches" | grep -c tgz)" = 0 ] && [ "$(SSH 'cat /root/exit_status' 2>/dev/null || echo 1)" != 0 ]; then
  log "runner failed before any star was saved; this share needs another machine"; exit 3; fi
log "done: $(ls "$d/batches" | grep -c tgz) batches, $(wc -l < "$d/missing.txt" 2>/dev/null || echo ?) stars missing, run took $(( ($(date +%s) - t0) / 60 )) min"
