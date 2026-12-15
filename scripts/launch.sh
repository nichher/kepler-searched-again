#!/bin/bash
# Launcher for a stage (GitHub Actions; KEY and API in the environment; settings in pilot.conf).
# Splits LIST (canonical decimal KICs, each once) over PODS pods named kepler-pilot-STAGE-k and
# starts scripts/pilot_pod_run.sh on each. Guards:
#   - resumes a STAGE: its pods that already started are kept, the others are replaced (no double shard);
#   - hourly price at most MAX_RATE; every started pod is reserved at rate x HOURS in res/ledger.csv
#     (branch pilot-results) and no pod is created once the reservations under BUDGET_TAG would
#     exceed BUDGET (stopAt makes rate x HOURS the most a pod can cost);
#   - each pod fetches this commit from GitHub (codeload, public repo) and cuts its own shard, so nothing is
#     uploaded through exec; all pods are created at once, then watched: a pod counts once the runner wrote
#     /root/searching (CUDA, the GPU fold check and the bit-exact gate passed); one that fails, never answers
#     in 20 min or is not searching in 45 min is deleted (unused reservation given back in the ledger) and its
#     shard goes to the next offer, up to MAX_TRIES pods per shard;
#   - stopAt = now + HOURS, restarts NEVER; no star is started in the last STOP_MARGIN_MIN minutes;
#     the pod's main process releases it 2 h after a successful run, 30 min after a failed one,
#     and 30 min after start when the runner never started.
set -u -o pipefail
source pilot.conf; source scripts/runpod_lib.sh; source scripts/res_git.sh
MAX_RATE=${MAX_RATE:-0.40}; BUDGET=${BUDGET:-200}; BUDGET_TAG=${BUDGET_TAG:-main}; STOP_MARGIN_MIN=${STOP_MARGIN_MIN:-60}
echo "Runpod: $(rp_balance)"
res_setup
LEDGER=res/ledger.csv
[ -f "$LEDGER" ] || echo "utc,stage,pod,id,gpu,rate,hours,reserved,tag,commit" > "$LEDGER"
reserved() { awk -F, -v t="$BUDGET_TAG" 'NR > 1 && $9 == t { s += $8 } END { printf "%.2f", s + 0 }' "$LEDGER"; }
ledger() { # ledger NAME ID GPU RATE HOURS [RESERVED]
  echo "$(date -u +%FT%TZ),$STAGE,$1,$2,$3,$4,$5,${6:-$(echo "$4 * $5" | bc -l | xargs printf %.3f)},$BUDGET_TAG,${GITHUB_SHA:-unknown}" >> "$LEDGER"
  res_push "ledger: $1 $2" || echo "  ledger push failed (kept locally)"; }
SHA=${GITHUB_SHA:?}; REPO=${GITHUB_REPOSITORY:-nichher/kepler-tps-rewrite}
grep -E '^[0-9]+$' "$LIST" | sed -E 's/^0+([0-9])/\1/' | awk '!seen[$0]++' > /tmp/canon.txt
NSH=$(( $(wc -l < /tmp/canon.txt) < PODS ? $(wc -l < /tmp/canon.txt) : PODS ))
# Each pod fetches this commit from GitHub itself (public repo) and cuts its own shard of LIST the same way
# (canonical, de-duplicated, line i -> shard i % PODS): nothing is uploaded through exec, which took
# minutes per pod and failed on some hosts. Then it starts scripts/pilot_pod_run.sh and keeps the pod
# alive until collected (released 30 min after start if the runner never started, 2 h after success,
# 30 min after a failure such as CUDA not working: exit 3).
podcmd() { # podcmd SHARD STOP_NEW
  local envs; envs=$(printf '%s\n' ${POD_ENV:-} "KR_COMMIT=$SHA" | base64 -w0)
  cat <<EOS
s=\$(date +%s); exec > /root/boot.log 2>&1
( command -v curl >/dev/null || { apt-get update -q && apt-get install -y -q curl ca-certificates; } ) >/dev/null 2>&1
mkdir -p /root/kepler && cd /root/kepler && for i in 1 2 3 4 5; do curl -fsSL --retry 3 https://codeload.github.com/$REPO/tar.gz/$SHA | tar xz --strip-components=1 && break; sleep 20; done
if [ -f scripts/pilot_pod_run.sh ]; then
  grep -E '^[0-9]+\$' $LIST | sed -E 's/^0+([0-9])/\1/' | awk '!seen[\$0]++' | awk -v p=$PODS -v k=$1 '(NR - 1) % p == k' > stars.txt
  echo $envs | base64 -d > pod.env; echo "shard $1: \$(wc -l < stars.txt) stars"
  nohup bash scripts/pilot_pod_run.sh stars.txt $MODE ${PIPELINE:-v1} $2 0 > /root/run.log 2>&1 &
fi
while [ ! -f /root/collected ]; do now=\$(date +%s); if [ ! -f /root/started ] && [ \$((now - s)) -gt 1800 ]; then break; fi; if [ -f /root/done ]; then lim=7200; [ "\$(cat /root/exit_status 2>/dev/null)" = 0 ] || lim=1800; [ \$((now - \$(stat -c %Y /root/done))) -gt \$lim ] && break; fi; sleep 60; done
EOS
}
# offers in order of preference: the fold is GPU-bound, so the most GPU per dollar first
# (no RTX 4090: kfold_cuda_screen.cu does not yet build for sm_89; every 4090 pod failed its build on 2026-12-15)
SPECS=("COMMUNITY|NVIDIA GeForce RTX 3090" "SECURE|NVIDIA GeForce RTX 3090" "COMMUNITY|NVIDIA RTX A5000"
       "SECURE|NVIDIA RTX A5000" "COMMUNITY|NVIDIA RTX A4500" "SECURE|NVIDIA RTX A4500"
       "COMMUNITY|NVIDIA RTX A4000" "SECURE|NVIDIA RTX A4000" "COMMUNITY|NVIDIA GeForce RTX 3090 Ti")
declare -A POD TRIES BORN RATE GPUN SKIP OK HAVE KEPT; NOBUDGET=0
create() { # create SHARD: first offer that is in stock, within MAX_RATE and budget. 0 created, 1 none, 2 budget
  local k=$1 name="kepler-pilot-$STAGE-$1" vc spec cloud gpu stop stop_new body pod id rate a
  for vc in $MIN_VCPU 8; do
    for spec in "${SPECS[@]}"; do
      [ -n "${SKIP[$k|$spec]:-}" ] && continue
      IFS='|' read -r cloud gpu <<< "$spec"
      if [ "$(echo "$(reserved) + $MAX_RATE * $HOURS > $BUDGET" | bc)" = 1 ]; then
        echo "budget: \$$(reserved) of \$$BUDGET reserved under '$BUDGET_TAG'; not launching $name"; return 2; fi
      stop=$(date -u -d "+$HOURS hours" +%Y-%m-%dT%H:%M:%SZ); stop_new=$(( $(date -d "$stop" +%s) - STOP_MARGIN_MIN * 60 ))
      a=$(jq -cn --arg c "$(podcmd "$k" "$stop_new")" '{entrypoint:["/bin/bash","-c"], cmd:[$c]}')
      body=$(jq -n --arg n "$name" --arg g "$gpu" --arg s "$stop" --arg cl "$cloud" --arg a "$a" --argjson vc "$vc" \
        '{name:$n, cloud:$cl, gpu:{id:$g, count:1, minVcpuCountPerGpu:$vc, minRamPerGpu:32}, image:"nvidia/cuda:12.6.3-devel-ubuntu24.04",
          args:$a, disk:40, stopAt:$s, restarts:{policy:"NEVER", terminateOnExit:true}}')
      pod=$(curl -s -m 60 -X POST -H "Authorization: Bearer $KEY" -H 'Content-Type: application/json' -d "$body" "$API/pods")
      id=$(echo "$pod" | jq -r '.id // empty' 2>/dev/null)
      [ -n "$id" ] || { echo "  $name: $cloud $gpu (>= $vc vCPU): $(echo "$pod" | jq -r '.detail // .message // .' 2>/dev/null | head -c 120)"; continue; }
      rate=$(echo "$pod" | jq -r '.costPerHr // .cost // empty')
      if [ -z "$rate" ] || [ "$(echo "$rate > $MAX_RATE" | bc)" = 1 ]; then
        echo "  $name: $cloud $gpu at \$${rate:-?}/hr is over MAX_RATE \$$MAX_RATE: deleting"; rp_del "$id" > /dev/null; SKIP[$k|$spec]=1; continue; fi
      POD[$k]=$id; RATE[$k]=$rate; GPUN[$k]="$gpu"; BORN[$k]=$(date +%s); TRIES[$k]=$(( ${TRIES[$k]:-0} + 1 ))
      SKIP[$k|$spec]=1   # a replacement for this shard tries the next offer first
      echo "pod $name = $id ($cloud $gpu, \$$rate/hr, try ${TRIES[$k]}), stops by $stop"
      ledger "$name" "$id" "$gpu" "$rate" "$HOURS"; return 0
    done
  done
  echo "pod $name: no offer in stock (tried again every 5 min)"; return 1
}
release() { # release SHARD: delete a pod that failed to start and give back the unused part of its reservation
  local k=$1 h; h=$(echo "scale=3; ($(date +%s) - ${BORN[$k]}) / 3600 + 0.05" | bc)
  rp_del "${POD[$k]}" > /dev/null || echo "  DELETE NOT CONFIRMED: ${POD[$k]}"
  ledger "kepler-pilot-$STAGE-$k" "${POD[$k]}" "${GPUN[$k]}" "${RATE[$k]}" 0 "$(echo "${RATE[$k]} * ($h - $HOURS)" | bc -l | xargs printf %.3f)"
  unset "POD[$k]"
}
# shards that already have a pod (an earlier launch of this STAGE): keep the ones that started, replace the rest
while read -r id name _; do HAVE[${name##*-}]=$id; done < <(rp_pods | awk -v p="kepler-pilot-$STAGE-" 'index($2, p) == 1')
for k in $(seq 0 $((NSH - 1))); do
  if [ -n "${HAVE[$k]:-}" ]; then
    st=""; for i in 1 2 3 4; do   # an exec can fail for a moment: never delete a running pod on one missed answer
      st=$(rp_ex "${HAVE[$k]}" 'test -f /root/started && echo yes || echo no' | jq -r '.stdout // empty' 2>/dev/null | tr -d '\n')
      [ -n "$st" ] && break; sleep 15; done
    if [ "$st" != no ] && [ -n "$(rp_pods | awk -v i="${HAVE[$k]}" '$1 == i && $4 == "RUNNING"')" ] && [ "$st" != yes ]; then
      echo "kepler-pilot-$STAGE-$k: ${HAVE[$k]} running but not answering: kept (the collector will see)"; KEPT[$k]=1; continue; fi
    if [ "$st" = yes ]; then echo "kepler-pilot-$STAGE-$k: ${HAVE[$k]} already running, kept"; KEPT[$k]=1; continue; fi
    echo "kepler-pilot-$STAGE-$k: ${HAVE[$k]} never started: deleting"; rp_del "${HAVE[$k]}" > /dev/null
  fi
  create "$k"; rc=$?
  [ $rc = 2 ] && { NOBUDGET=1; break; }
done
# watch: a pod counts once /root/searching exists (setup, CUDA and the gate passed). One that fails (done,
# exit != 0), never answers within 20 min, or is not searching after 45 min is deleted, and its shard goes
# to the next offer, up to MAX_TRIES pods per shard.
MAX_TRIES=${MAX_TRIES:-4}; t_end=$(( $(date +%s) + ${WATCH_MIN:-70} * 60 )); last_fill=$(date +%s)
while [ "$(date +%s)" -lt "$t_end" ]; do
  pending=0
  for k in $(seq 0 $((NSH - 1))); do   # shards still without a pod (no stock earlier): try again every 5 min
    [ -n "${KEPT[$k]:-}" ] || [ -n "${POD[$k]:-}" ] || [ "${TRIES[$k]:-0}" -ge "$MAX_TRIES" ] || [ "$NOBUDGET" = 1 ] && continue
    pending=1
    if [ $(( $(date +%s) - last_fill )) -ge 300 ]; then create "$k"; [ $? = 2 ] && NOBUDGET=1; fi
  done
  [ $(( $(date +%s) - last_fill )) -ge 300 ] && last_fill=$(date +%s)
  for k in "${!POD[@]}"; do
    [ -n "${OK[$k]:-}" ] && continue
    pending=1; age=$(( $(date +%s) - BORN[$k] ))
    r=$(rp_ex "${POD[$k]}" 'if [ -f /root/searching ]; then echo searching; elif [ -f /root/done ]; then echo "failed $(cat /root/exit_status) $(tail -n 3 /root/run.log | tr "\n" " ")"; elif [ -f /root/started ]; then echo setup; else echo "boot $(tail -n 2 /root/boot.log 2>/dev/null | tr "\n" " ")"; fi' | jq -r '.stdout // empty' 2>/dev/null | tr -d '\n')
    case "$r" in
      searching*) OK[$k]=1; echo "$(date -u +%T) kepler-pilot-$STAGE-$k ${POD[$k]} (${GPUN[$k]}): searching after $((age / 60)) min";;
      failed*|"")
        if [ -n "$r" ] || [ "$age" -gt 1200 ]; then
          echo "$(date -u +%T) kepler-pilot-$STAGE-$k ${POD[$k]} (${GPUN[$k]}): ${r:-no answer for $((age / 60)) min}: replacing"
          release "$k"; [ "${TRIES[$k]}" -lt "$MAX_TRIES" ] && create "$k"
        fi;;
      *)
        if [ "$age" -gt 2700 ]; then
          echo "$(date -u +%T) kepler-pilot-$STAGE-$k ${POD[$k]}: still '$r' after 45 min: replacing"
          release "$k"; [ "${TRIES[$k]}" -lt "$MAX_TRIES" ] && create "$k"
        fi;;
    esac
  done
  [ "$pending" = 0 ] && break
  sleep 60
done
n=0; for k in "${!OK[@]}"; do n=$((n + 1)); done
echo "$n new pods searching (plus any kept from an earlier launch); reserved \$$(reserved) of \$$BUDGET under '$BUDGET_TAG'"
for k in "${!POD[@]}"; do [ -n "${OK[$k]:-}" ] || echo "  kepler-pilot-$STAGE-$k ${POD[$k]}: not confirmed yet (left running; it releases itself if it fails)"; done
[ "$n" -gt 0 ] || [ "${#HAVE[@]}" -gt 0 ]
