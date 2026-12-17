#!/bin/bash
# Launcher for a stage (GitHub Actions; KEY and API in the environment; settings in pilot.conf).
# Splits LIST (canonical decimal KICs, each once) over PODS pods named kepler-pilot-STAGE-k and
# starts scripts/pilot_pod_run.sh on each. Guards:
#   - refuses a STAGE that already has pods (no double launch of a shard);
#   - hourly price at most MAX_RATE; every started pod is reserved at rate x HOURS in res/ledger.csv
#     (branch pilot-results) and no pod is created once the reservations under BUDGET_TAG would
#     exceed BUDGET (stopAt makes rate x HOURS the most a pod can cost);
#   - a pod counts as launched only when it answered, CUDA works on it, the code + its shard arrived intact
#     (sha256) and the runner wrote /root/started; otherwise it is deleted and the next offer tried;
#   - stopAt = now + HOURS, restarts NEVER; no star is started in the last STOP_MARGIN_MIN minutes;
#     the pod's main process releases it 2 h after a successful run, 30 min after a failed one,
#     and 30 min after start when the runner never started.
set -u -o pipefail
source pilot.conf; source scripts/runpod_lib.sh; source scripts/res_git.sh
MAX_RATE=${MAX_RATE:-0.40}; BUDGET=${BUDGET:-200}; BUDGET_TAG=${BUDGET_TAG:-main}; STOP_MARGIN_MIN=${STOP_MARGIN_MIN:-60}
echo "Runpod: $(rp_balance)"
all_pods=$(rp_pods) || { echo "cannot list pods (API error): not launching"; exit 1; }   # DeepSeek audit 2026-12-17
existing=$(echo "$all_pods" | awk -v p="kepler-pilot-$STAGE-" 'index($2, p) == 1')
[ -z "$existing" ] || { echo "stage $STAGE already has pods; collect or delete them, or use a new STAGE:"; echo "$existing"; exit 1; }
res_setup
LEDGER=res/ledger.csv
[ -f "$LEDGER" ] || echo "utc,stage,pod,id,gpu,rate,hours,reserved,tag,commit" > "$LEDGER"
reserved() { awk -F, -v t="$BUDGET_TAG" 'NR > 1 && $9 == t { s += $8 } END { printf "%.2f", s + 0 }' "$LEDGER"; }
git archive --format=tar -o base.tar HEAD
mkdir -p shards; rm -f shards/*
grep -E '^[0-9]+$' "$LIST" | sed -E 's/^0+([0-9])/\1/' | awk '!seen[$0]++' | awk -v p="$PODS" '{ print > ("shards/" (NR - 1) % p) }'
CMD='s=$(date +%s); while [ ! -f /root/collected ]; do now=$(date +%s); if [ ! -f /root/started ] && [ $((now - s)) -gt 1800 ]; then break; fi; if [ -f /root/done ]; then lim=7200; [ "$(cat /root/exit_status 2>/dev/null)" = 0 ] || lim=1800; [ $((now - $(stat -c %Y /root/done))) -gt $lim ] && break; fi; sleep 60; done'
ARGS=$(jq -cn --arg c "$CMD" '{entrypoint:["/bin/bash","-c"], cmd:[$c]}')
# offers in order of preference: the fold is GPU-bound, so the most GPU per dollar first
SPECS=("COMMUNITY|NVIDIA GeForce RTX 3090" "COMMUNITY|NVIDIA GeForce RTX 4090" "COMMUNITY|NVIDIA RTX A5000"
       "COMMUNITY|NVIDIA RTX A4500" "SECURE|NVIDIA GeForce RTX 3090" "SECURE|NVIDIA RTX A5000"
       "COMMUNITY|NVIDIA RTX A4000" "SECURE|NVIDIA RTX A4000")
launched=0
for k in $(seq 0 $((PODS - 1))); do
  [ -s "shards/$k" ] || continue
  name="kepler-pilot-$STAGE-$k"; ok=0
  printf '%s\n' ${POD_ENV:-} "KR_COMMIT=${GITHUB_SHA:-unknown}" > pod.env
  cp base.tar pod.tar && tar rf pod.tar --transform 's,.*,stars.txt,' "shards/$k" && tar rf pod.tar pod.env && gzip -nf pod.tar || exit 1
  for vc in $MIN_VCPU 8; do
    for spec in "${SPECS[@]}"; do
      IFS='|' read -r cloud gpu <<< "$spec"
      if [ "$(echo "$(reserved) + $MAX_RATE * $HOURS > $BUDGET" | bc)" = 1 ]; then
        echo "budget: \$$(reserved) of \$$BUDGET reserved under '$BUDGET_TAG'; not launching $name"; break 3
      fi
      stop=$(date -u -d "+$HOURS hours" +%Y-%m-%dT%H:%M:%SZ); stop_new=$(( $(date -d "$stop" +%s) - STOP_MARGIN_MIN * 60 ))
      body=$(jq -n --arg n "$name" --arg g "$gpu" --arg s "$stop" --arg cl "$cloud" --arg a "$ARGS" --argjson vc "$vc" \
        '{name:$n, cloud:$cl, gpu:{id:$g, count:1, minVcpuCountPerGpu:$vc, minRamPerGpu:32}, image:"nvidia/cuda:12.6.3-devel-ubuntu24.04",
          args:$a, disk:40, stopAt:$s, restarts:{policy:"NEVER", terminateOnExit:true}}')
      pod=$(curl -s -m 60 -X POST -H "Authorization: Bearer $KEY" -H 'Content-Type: application/json' -d "$body" "$API/pods")
      id=$(echo "$pod" | jq -r '.id // empty' 2>/dev/null)
      [ -n "$id" ] || { echo "  $cloud $gpu (>= $vc vCPU): $(echo "$pod" | jq -r '.detail // .message // .' 2>/dev/null | head -c 160)"; continue; }
      rate=$(echo "$pod" | jq -r '.costPerHr // .cost // empty')
      vcpu=$(echo "$pod" | jq -r '.gpu.vcpuCount // .vcpuCount // 0')
      echo "pod $name = $id ($cloud $gpu) \$${rate:-?}/hr, vCPU $(echo "$pod" | jq -r '.gpu.vcpuCount // .vcpuCount // "?"'), stops by $stop"
      ledger_pod() { echo "$(date -u +%FT%TZ),$STAGE,$name,$id,$gpu,$rate,$1,$(echo "$rate * $1" | bc -l | xargs printf %.3f),$BUDGET_TAG,${GITHUB_SHA:-unknown}" >> "$LEDGER"
                     res_push "ledger: $name $id" || echo "  ledger push failed (kept locally)"; }
      if [ -z "$rate" ] || [ "$(echo "$rate > $MAX_RATE" | bc)" = 1 ]; then
        echo "  rate unknown or over MAX_RATE \$$MAX_RATE: deleting"
        # a pod whose deletion is not confirmed may run to stopAt: reserve its full time (DeepSeek audit 2026-12-17)
        # unknown rate: reserve it at MAX_RATE (DeepSeek second check)
        rp_del "$id" || { echo "  DELETE NOT CONFIRMED: $id"; rate=${rate:-$MAX_RATE}; ledger_pod "$HOURS"; }; continue
      fi
      ledger() { echo "$(date -u +%FT%TZ),$STAGE,$name,$id,$gpu,$rate,$1,$(echo "$rate * $1" | bc -l | xargs printf %.3f),$BUDGET_TAG,${GITHUB_SHA:-unknown}" >> "$LEDGER"
                 res_push "ledger: $name $id" || echo "  ledger push failed (kept locally)"; }
      started=0
      if rp_ready "$id"; then   # answers, and a CUDA allocation works
        rp_ex "$id" 'apt-get update -q >/dev/null 2>&1; apt-get install -y -q curl >/dev/null 2>&1; nproc; cat /sys/fs/cgroup/cpu.max' | jq -r .stdout
        if rp_upload "$id" pod.tar.gz; then
          r=$(rp_ex "$id" "cd /root/kepler && wc -l < stars.txt && (nohup bash scripts/pilot_pod_run.sh stars.txt $MODE ${PIPELINE:-v1} $stop_new $vcpu > /root/run.log 2>&1 &); sleep 5; test -f /root/started && echo started")
          echo "$r" | jq -r .stdout; echo "$r" | jq -r .stdout | grep -qx started && started=1
        else echo "  upload failed"; fi
      else echo "  pod never answered, or CUDA does not work on it"; fi
      if [ "$started" = 1 ]; then ledger "$HOURS"; ok=1; launched=$((launched + 1)); break 2; fi
      echo "  not started: deleting"
      if rp_del "$id"; then ledger 0.25   # what a pod that never started may have cost (about a quarter hour)
      else echo "  DELETE NOT CONFIRMED: $id"; ledger "$HOURS"; fi   # may run to stopAt (DeepSeek audit 2026-12-17)
    done
  done
  [ "$ok" = 1 ] || echo "pod $name: not launched"
done
echo "$launched of $(ls shards | wc -l) pods launched; reserved \$$(reserved) of \$$BUDGET under '$BUDGET_TAG'"
[ "$launched" -gt 0 ]
