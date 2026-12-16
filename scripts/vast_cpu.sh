#!/bin/bash
# One Vast.ai machine used for its CPUs (Nick, 2026-12-16: "Stop running stuff on slow stuff"): glow shards and
# vetting that otherwise queue on Vultr, the RockPro64 or the laptop. Run from vast.yml (ACTION=cpu) with the
# vastai CLI, an SSH key and branch pilot-results in ./res, like scripts/vast_bench.sh.
#   KIND=glow: tools/analysis/glow_batch.py on lines GLOW_START + GLOW_COUNT of GLOW_LIST; results go to
#              pilot-results results/glow/$STAGE/ (scripts/glow_commit_results.sh), every COLLECT_MIN minutes.
#   KIND=vet:  scripts/vet_live.sh in local mode (VL_LOCAL_OUT) on VET_STAGES, VET_WORKERS workers; the machine
#              only reads the public repo; this job copies its out/*.csv back and pushes them to branch vet-live.
# The machine holds no GitHub token. Guards as in vast_bench.sh: onstart self-destroy after HOURS, trap destroy.
# env: KIND STAGE MIN_CPU MAX_RATE RUN_MIN HOURS COLLECT_MIN (+ GLOW_* or VET_STAGES VET_WORKERS VET_HOURS) KLAB
set -u -o pipefail
LABEL="${KLAB:-kepler}-$STAGE-cpu-${RANK:-0}"
V() { vastai "$@"; }
log() { echo "[$LABEL] $*"; }
REPO_URL=https://github.com/${GITHUB_REPOSITORY:-nichher/kepler-tps-rewrite}.git
q="cpu_cores_effective>=${MIN_CPU:-64} reliability>0.97 inet_down>=500 disk_space>=60 dph_total<=${MAX_RATE:-0.60} verified=true rentable=true"
SKIP_IPS=${SKIP_IPS:-"137.175.22.196 38.34.175.110"}
# most CPUs per dollar among the offers under MAX_RATE (not mainland China: no GitHub / apt there, main08); US/CA hosts
# only unless CPU_ANY_GEO=1 (the light curves are on S3 us-east-1; distant hosts ran glow at 700-4,000 stars/h)
offer=$(V search offers "$q" -o 'dph_total' --raw | jq -c --argjson r "${RANK:-0}" --arg skip "$SKIP_IPS" \
  '[.[] | select((.public_ipaddr // "") as $ip | ($skip | split(" ") | index($ip)) | not)
       | select((.geolocation // "") | test(", (CN)$") | not)
       | select(env.CPU_ANY_GEO == "1" or ((.geolocation // "") | test(", (US|CA)$")))] | sort_by(-(.cpu_cores_effective / .dph_total)) | .[$r] // empty')
[ -n "$offer" ] || { log "no offer for: $q"; exit 2; }
oid=$(echo "$offer" | jq -r .id); rate=$(echo "$offer" | jq -r '.dph_total | . * 1000 | round / 1000'); cpus=$(echo "$offer" | jq -r '.cpu_cores_effective | floor')
log "offer $oid: \$$rate/h, $cpus CPUs ($(echo "$offer" | jq -r .cpu_name)), $(echo "$offer" | jq -r '.cpu_ram / 1024 | floor') GB RAM, $(echo "$offer" | jq -r '.inet_down | floor') Mb/s, $(echo "$offer" | jq -r .geolocation)"
need_min=$(( 15 + ${RUN_MIN:-240} + 30 ))
[ "$(echo "${HOURS:-5} * 60 < $need_min" | bc -l)" = 1 ] && HOURS=$(echo "scale=2; $need_min / 60" | bc -l)
guard="(sleep $(printf %.0f "$(echo "${HOURS:-5} * 3600" | bc -l)"); curl -s -X DELETE -H \"Authorization: Bearer \$CONTAINER_API_KEY\" https://console.vast.ai/api/v0/instances/\$CONTAINER_ID/) > /root/guard.log 2>&1 &"
r=$(V create instance "$oid" --image ubuntu:24.04 --disk 60 --ssh --direct --label "$LABEL" --onstart-cmd "$guard" --raw)
iid=$(echo "$r" | jq -r '.new_contract // empty')
[ -n "$iid" ] || { log "create failed: $r"; exit 2; }
trap 'log "destroying $iid"; V destroy instance "$iid" -y >/dev/null 2>&1 || V destroy instance "$iid" >/dev/null 2>&1' EXIT
echo "$(date -u +%FT%TZ),$STAGE,$LABEL,$iid,cpu$cpus,$rate,${HOURS:-5},$(echo "$rate * ${HOURS:-5}" | bc -l | xargs printf %.3f),${BUDGET_TAG:-research},${GITHUB_SHA:-unknown},vast" >> res/ledger.csv
log "instance $iid; waiting for SSH"
S=""
for i in $(seq 90); do
  st=$(V show instance "$iid" --raw 2>/dev/null | jq -r '.actual_status // empty')
  if [ "$st" = running ]; then
    [ "${attached:-}" ] || { V attach ssh "$iid" "$(cat ~/.ssh/id_ed25519.pub)" > /dev/null 2>&1; attached=1; sleep 5; }
    url=$(V ssh-url "$iid" 2>/dev/null | tail -1)
    h=$(echo "$url" | sed -E 's#ssh://([^@]+)@([^:]+):([0-9]+).*#\1@\2#'); p=$(echo "$url" | sed -E 's#.*:([0-9]+)$#\1#')
    if [ -n "$h" ] && ssh -o StrictHostKeyChecking=no -o ConnectTimeout=10 -o BatchMode=yes -p "$p" "$h" true 2>/dev/null; then S="$h"; P=$p; break; fi
  fi
  sleep 10
done
[ -n "$S" ] || { log "never reachable (status ${st:-?})"; exit 3; }
SSH() { ssh -o StrictHostKeyChecking=no -o ServerAliveInterval=30 -o BatchMode=yes -p "$P" "$S" "$@"; }
log "up at $S:$P after $((i * 10)) s; $(SSH nproc) CPUs seen"
git archive --format=tar.gz -o /tmp/$LABEL.tgz HEAD
SSH 'mkdir -p /root/kepler /root/out' && scp -q -o StrictHostKeyChecking=no -P "$P" /tmp/$LABEL.tgz "$S:/root/src.tgz" \
  && SSH 'cd /root/kepler && tar xzf /root/src.tgz' || { log "upload failed"; exit 3; }
stop=$(( $(date +%s) + 15 * 60 + ${RUN_MIN:-240} * 60 ))
cat > /tmp/$LABEL.run <<RUN
set -u
end() { echo "\$1" > /root/exit_status; touch /root/done; exit 0; }
export DEBIAN_FRONTEND=noninteractive
# public resolvers: glowv2f/h hosts failed most S3 lookups ("Temporary failure in name resolution") on the host's DNS
cp /etc/resolv.conf /root/resolv.conf.host 2>/dev/null; printf 'nameserver 1.1.1.1\nnameserver 8.8.8.8\noptions attempts:3 timeout:2\n' > /etc/resolv.conf
timeout 1200 apt-get -q -o DPkg::Lock::Timeout=600 update > /root/apt.log 2>&1 || end apt-update-failed
timeout 1200 apt-get -q -y -o DPkg::Lock::Timeout=600 install --no-install-recommends git ca-certificates curl gawk \
  python3 python3-numpy python3-scipy python3-astropy python3-matplotlib >> /root/apt.log 2>&1 || end apt-install-failed
python3 -c "import numpy, scipy, astropy, matplotlib" >> /root/apt.log 2>&1 || end python-imports-failed
# one thread per worker process: OpenBLAS/OpenMP otherwise start a thread per HOST cpu in every worker (a 64-core
# rental on a 128-thread host ran glow 12x slower than Vultr, 1,200 vs 14,359 stars/h; vultr_glow_vm.sh sets the same)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONWARNINGS=ignore
cd /root/kepler; touch /root/started
if [ "$KIND" = glow ]; then
  # the glow code and lists are on branch GLOW_CODE_BRANCH (default vultr-run), cloned read-only from the public repo
  git clone -q --depth 1 --branch ${GLOW_CODE_BRANCH:-vultr-run} $REPO_URL /root/gk || end clone-failed
  cd /root/gk; mkdir -p /root/out/$STAGE /root/tmp
  python3 -I tools/analysis/glow_batch.py --list "${GLOW_LIST}" --start ${GLOW_START} --count ${GLOW_COUNT} \
    --out /root/out/$STAGE --tmp /root/tmp --known data/known/dr25_koi_ephem.csv --workers $cpus \
    --fetch-threads ${GLOW_FETCH_THREADS:-6} --deadline $stop > /root/out/$STAGE/batch.log 2>&1
  rc=\$?; echo "vast $iid $cpus CPUs $rate per h exit \$rc" > /root/out/$STAGE/vm_run.txt; end \$rc
else
  # the vetting code is branch VET_CODE_BRANCH (default vet-live-code), cloned read-only from the public repo
  git clone -q --filter=blob:none --branch ${VET_CODE_BRANCH:-vet-live-code} $REPO_URL /root/vk || end clone-failed
  cd /root/vk
  n=$cpus; w=${VET_WORKERS:-8}; p=\$(( n / w )); [ \$p -ge 1 ] || p=1
  for k in \$(seq \$w); do
    VL_STAGES="${VET_STAGES}" VL_LOCAL_OUT=/root/out/vet VL_STATE=/root/vl\$k VL_IDLE_S=120 \
      bash scripts/vet_live.sh "vast$iid-\$k" \$p $stop > /root/vl\$k.log 2>&1 &
    sleep 5
  done
  wait; end 0
fi
RUN
scp -q -o StrictHostKeyChecking=no -P "$P" /tmp/$LABEL.run "$S:/root/run.sh" && SSH '(nohup bash /root/run.sh > /root/run.log 2>&1 &); sleep 2' \
  || { log "runner did not start"; exit 3; }
t0=$(date +%s); last=$t0
collect() {   # copy /root/out back and push it; $1 = periodic | final
  rm -rf /tmp/$LABEL-out; mkdir -p /tmp/$LABEL-out
  # copy a snapshot: tar of files still being written exits 1 ("file changed as we read it"), which under
  # pipefail made every copy fail once the shard's files grew (glowv2d lost its last 9,000 stars this way)
  SSH 'rm -rf /root/snap && cp -a /root/out /root/snap && cd /root/snap && tar czf - .' 2>/dev/null | tar xzf - -C /tmp/$LABEL-out || { log "copy failed ($1)"; return 1; }
  if [ "$KIND" = glow ]; then
    [ -f /tmp/$LABEL-out/$STAGE/status.txt ] || { log "no status.txt yet"; return 0; }
    log "$1: $(wc -l < /tmp/$LABEL-out/$STAGE/status.txt) stars done"
    ( flock 9; bash scripts/glow_commit_results.sh /tmp/$LABEL-out "$PWD/res" ) 9> /tmp/res.lock
  else
    [ -d /tmp/$LABEL-out/vet/out ] || { log "no vetted batches yet"; return 0; }
    log "$1: $(find /tmp/$LABEL-out/vet/out -name '*.csv' | wc -l) batches vetted"
    bash scripts/vet_push_local.sh /tmp/$LABEL-out/vet/out "vast $LABEL $1"
  fi
}
deadline=$(( t0 + (need_min - 10) * 60 ))
[ -z "${JOB_DEADLINE:-}" ] || [ $(( JOB_DEADLINE - 15 * 60 )) -ge "$deadline" ] || deadline=$(( JOB_DEADLINE - 15 * 60 ))
while ! SSH 'test -f /root/done' 2>/dev/null; do
  [ "$(date +%s)" -lt "$deadline" ] || { log "deadline; collecting what is done"; break; }
  if [ $(( $(date +%s) - last )) -ge $(( ${COLLECT_MIN:-15} * 60 )) ]; then collect periodic; last=$(date +%s); fi
  sleep 60
done
SSH 'tail -n 5 /root/run.log; cat /root/exit_status; tail -n 3 /root/vl1.log /root/out/*/batch.log 2>/dev/null' || true
for k in 1 2 3; do collect final && break; sleep 30; done
log "done after $(( ($(date +%s) - t0) / 60 )) min"
