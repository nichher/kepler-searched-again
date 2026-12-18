#!/bin/bash
# ONE Vast.ai RTX 3090 (on demand) for the perf-opt equivalence bench (workflow perf-vast-bench.yml; run from the repo root
# with the vastai CLI set up and an SSH key in ~/.ssh/id_ed25519). Rents the cheapest acceptable offer, clones the repo on
# it at CODE_COMMIT, runs tools/perf/pod_equiv_bench.sh LIST BASE_REF, copies bench.log and eq_results.tgz to res/, destroys
# the machine and confirms with an instance-list read. Every vastai call has a timeout. Exit: 0 done, 2 no offer / gate,
# 3 machine unreachable, 4 bench failed or unfinished.
set -u -o pipefail
LABEL="${KLAB:-pv}-equiv"; RES=${RES:-res}; mkdir -p "$RES"
V() { timeout 120 vastai "$@"; }
log() { echo "[$LABEL $(date -u +%T)] $*"; }
SKIP_IPS=${SKIP_IPS:-"137.175.22.196 38.34.175.110"}
q="num_gpus=1 gpu_name=RTX_3090 cpu_cores_effective>=${MIN_CPU:-16} cuda_vers>=12.6 reliability>0.97 inet_down>=200 disk_space>=60 dph_total<=${MAX_RATE:-0.45} verified=true rentable=true"
offers=$(V search offers "$q" -o dph_total --raw) || { log "offer search failed"; exit 2; }
# cheapest by rate + ~6 GB of downloads (baseline tree, 4 runs, CUDA tools) at the host's download price; hosts over MAX_DL_COST $/GB skipped
list=$(echo "$offers" | jq -c --arg skip "$SKIP_IPS" --argjson mx "${MAX_DL_COST:-0.03}" \
  '[.[] | select(((.public_ipaddr // "") as $ip | ($skip | split(" ") | index($ip)) | not) and ((.inet_down_cost // 0) <= $mx) and ((.geolocation // "") | test(", CN$") | not))] | sort_by(.dph_total + ((.inet_down_cost // 0) * 6)) | .[0:3]')
[ "$(echo "$list" | jq length)" -gt 0 ] || { log "no offer for: $q"; exit 2; }
HOURS=${HOURS:-3}; CAP=${SPEND_CAP:-3.00}
guard="(sleep $(printf %.0f "$(echo "$HOURS * 3600" | bc -l)"); for t in 1 2 3 4 5; do curl -sSf --max-time 30 -X DELETE -H \"Authorization: Bearer \$CONTAINER_API_KEY\" https://console.vast.ai/api/v0/instances/\$CONTAINER_ID/ && break; sleep 60; done) > /root/guard.log 2>&1 &"
iid=""; rate=0
destroy() {   # retry and confirm with an instance-list read
  [ -n "$iid" ] || return 0
  log "destroying $iid"
  for t in 1 2 3; do
    V destroy instance "$iid" -y >/dev/null 2>&1 || V destroy instance "$iid" >/dev/null 2>&1
    sleep 10
    if cur=$(V show instances --raw 2>/dev/null) && echo "$cur" | jq -e . >/dev/null 2>&1; then
      echo "$cur" | jq -e --argjson i "$iid" 'any(.[]; .id == $i)' >/dev/null || { log "CONFIRMED destroyed $iid (instance list read OK, id not listed)"; iid=""; return 0; }
    fi
  done
  log "WARNING: instance $iid not confirmed destroyed (the workflow's cleanup step tries again)"
}
trap destroy EXIT
n=$(echo "$list" | jq length); S=""
for k in $(seq 0 $((n - 1))); do
  offer=$(echo "$list" | jq -c ".[$k]"); oid=$(echo "$offer" | jq -r .id)
  rate=$(echo "$offer" | jq -r '.dph_total | . * 1000 | round / 1000'); cpus=$(echo "$offer" | jq -r '.cpu_cores_effective | floor')
  reserved=$(echo "$rate * $HOURS + ${MAX_DL_COST:-0.03} * 30" | bc -l)
  log "offer $oid: \$$rate/h, $cpus CPUs ($(echo "$offer" | jq -r .cpu_name)), $(echo "$offer" | jq -r '.cpu_ram / 1024 | floor') GB RAM, dl \$$(echo "$offer" | jq -r '.inet_down_cost // "?"')/GB, $(echo "$offer" | jq -r .geolocation); worst case \$$(printf %.2f "$reserved") of cap \$$CAP"
  [ "$(echo "$reserved <= $CAP" | bc -l)" = 1 ] || { log "SPEND GATE: worst case over the cap; not renting"; exit 2; }
  r=$(V create instance "$oid" --image nvidia/cuda:12.6.3-devel-ubuntu24.04 --disk 60 --ssh --direct --label "$LABEL" --onstart-cmd "$guard" --raw) || true
  iid=$(echo "$r" | jq -r '.new_contract // empty' 2>/dev/null) || iid=""
  [ -n "$iid" ] || { log "create failed: $(echo "$r" | head -c 300)"; continue; }
  log "instance $iid; waiting for SSH"
  echo "$(date -u +%FT%TZ),perf-vast-bench,$LABEL,$iid,RTX_3090,$rate,$HOURS" >> "$RES/ledger.csv"
  attached=""
  for i in $(seq 90); do
    st=$(V show instance "$iid" --raw 2>/dev/null | jq -r '.actual_status // empty')
    if [ "$st" = running ]; then
      [ -n "$attached" ] || { V attach ssh "$iid" "$(cat ~/.ssh/id_ed25519.pub)" > /dev/null 2>&1; attached=1; sleep 5; }
      url=$(V ssh-url "$iid" 2>/dev/null | tail -1)
      h=$(echo "$url" | sed -E 's#ssh://([^@]+)@([^:]+):([0-9]+).*#\1@\2#'); p=$(echo "$url" | sed -E 's#.*:([0-9]+)$#\1#')
      if [ -n "$h" ] && timeout 30 ssh -o StrictHostKeyChecking=no -o ConnectTimeout=10 -o BatchMode=yes -p "$p" "$h" true 2>/dev/null; then S="$h"; P=$p; break; fi
    fi
    sleep 10
  done
  [ -n "$S" ] && { log "up at $S:$P after $((i * 10)) s"; break; }
  log "never reachable (status ${st:-?}); destroying and trying the next offer"; destroy
done
[ -n "$S" ] || { log "no machine reachable"; exit 3; }
SSH() { timeout "${SSH_T:-120}" ssh -o StrictHostKeyChecking=no -o ServerAliveInterval=30 -o BatchMode=yes -p "$P" "$S" "$@"; }
SCPT() { local t=$1; shift; timeout "$t" scp -q -o StrictHostKeyChecking=no -P "$P" "$@"; }
cat > /tmp/run_bench.sh <<RB
#!/bin/bash
set -u -o pipefail
export DEBIAN_FRONTEND=noninteractive
for a in 1 2 3 4; do apt-get update -q >/dev/null 2>&1 && break; sleep 20; done
for a in 1 2 3; do apt-get install -y -q git ca-certificates curl bc >/dev/null 2>&1 && break; sleep 20; done
git clone -q --filter=blob:none https://github.com/nichher/kepler-tps-rewrite /root/kepler || { echo 1 > /root/exit_status; touch /root/bench.done; exit 1; }
cd /root/kepler && git checkout -q ${CODE_COMMIT} || { echo 1 > /root/exit_status; touch /root/bench.done; exit 1; }
git fetch -q origin perf-vast-bench && git show FETCH_HEAD:${BENCH_SCRIPT:-tools/perf/pod_equiv_bench.sh} > /tmp/bench_script.sh && cp /tmp/bench_script.sh ${BENCH_SCRIPT:-tools/perf/pod_equiv_bench.sh} || echo 'bench script fetch failed'
{ git rev-parse HEAD; git rev-parse ${BASE_REF}; nvidia-smi --query-gpu=name,driver_version --format=csv,noheader; nproc; } > /root/commit.txt 2>&1
bash ${BENCH_SCRIPT:-tools/perf/pod_equiv_bench.sh} ${LIST} ${BASE_REF} ${BENCH_ARGS:-} 2>&1 | tee /root/bench.log
echo \${PIPESTATUS[0]} > /root/exit_status
touch /root/bench.done
RB
SSH 'cat > /root/run_bench.sh' < /tmp/run_bench.sh && SSH '(nohup bash /root/run_bench.sh > /root/boot.log 2>&1 < /dev/null &); sleep 3; pgrep -f run_bench.sh >/dev/null' || { log "could not start the bench"; exit 3; }
t0=$(date +%s); fails=0; k=0
log "bench started; polling every 60 s (limit ${RUN_MAX_MIN:-150} min)"
while ! SSH_T=60 SSH 'test -f /root/bench.done' 2>/dev/null; do
  if [ $(( $(date +%s) - t0 )) -ge $(( ${RUN_MAX_MIN:-150} * 60 )) ]; then log "TIME LIMIT: stopping the wait"; break; fi
  if ! SSH_T=60 SSH true 2>/dev/null; then fails=$((fails + 1)); [ "$fails" -ge 10 ] && { log "machine unreachable 10 times in a row"; break; }; else fails=0; fi
  k=$((k + 1)); [ $((k % 5)) = 0 ] && log "$((($(date +%s) - t0) / 60)) min: $(SSH_T=60 SSH 'tail -n 1 /root/bench.log 2>/dev/null | cut -c1-160' 2>/dev/null)"
  sleep 60
done
log "copying results back"
for f in bench.log eq_results.tgz exit_status commit.txt boot.log; do SCPT 1800 "$S:/root/$f" "$RES/$f" 2>/dev/null || log "no $f copied"; done
ls -la "$RES"
SSH_T=60 SSH 'tail -n 5 /root/bench.log' || true
inst=$(V show instance "$iid" --raw 2>/dev/null | jq -c 'with_entries(select(.key | test("^(dph_total|duration|start_date|end_date|actual_status|total_cost|.*cost.*|.*billed.*)$")))' 2>/dev/null) && log "instance billing fields: $inst"
est=$(echo "$(( $(date +%s) - t0 )) / 3600 * $rate" | bc -l); log "machine wall about $((( $(date +%s) - t0) / 60)) min after the bench start; rate x that = \$$(printf %.3f "$est") (plus setup time and download fees)"
pst=$(cat "$RES/exit_status" 2>/dev/null || echo unknown)
destroy
case "$pst" in 0) log "bench exit 0"; exit 0;; *) log "BENCH FAILED OR UNFINISHED (exit $pst)"; exit 4;; esac
