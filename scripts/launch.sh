#!/bin/bash
# Launcher AND collector for a stage (GitHub Actions; KEY and API in the environment; settings in pilot.conf).
# Splits LIST (canonical decimal KICs, each once) over PODS pods named kepler-pilot-STAGE-k and starts
# scripts/pilot_pod_run.sh on each, then stays to collect: every COLLECT_EVERY_MIN it runs scripts/collect.sh
# for this stage, which copies each pod's finished results to branch pilot-results and deletes a pod only
# after its results are pushed (or, for a pod whose container already exited, after its unfinished stars
# are written down as lost). Guards:
#   - the stage's LIST, PODS and commit are written to results/STAGE/shards.conf before any pod starts, so a
#     lost pod's shard can always be listed; a resume adopts only pods started for the same LIST and PODS;
#   - hourly price at most MAX_RATE; every started pod is reserved at rate x HOURS in res/ledger.csv
#     (branch pilot-results) BEFORE it may run: if that reservation cannot be pushed, the pod is deleted and
#     nothing more is launched; no pod is created once the reservations under BUDGET_TAG would exceed BUDGET;
#   - a create whose answer is lost (timeout) is looked up by name and adopted, never duplicated;
#   - a reservation is given back only after the API confirms the pod's deletion;
#   - the pod list must load (fail closed): an API error stops the launch instead of looking like "no pods";
#   - each pod fetches this commit from GitHub (codeload, public repo) and cuts its own shard; a pod counts once
#     the runner wrote /root/searching; one that fails, never answers in 20 min or is not searching in 45 min
#     is deleted and its shard goes to the next offer, up to MAX_TRIES pods per shard;
#   - stopAt = now + HOURS, restarts NEVER; no star is started in the last STOP_MARGIN_MIN minutes, which leaves
#     the collector time to copy the results; a finished pod stays up (idle) only until it is collected.
set -u -o pipefail
source pilot.conf; source scripts/runpod_lib.sh; source scripts/res_git.sh
MAX_RATE=${MAX_RATE:-0.40}; BUDGET=${BUDGET:-200}; BUDGET_TAG=${BUDGET_TAG:-main}; STOP_MARGIN_MIN=${STOP_MARGIN_MIN:-60}
T0=$(date +%s); JOB_MIN=${JOB_MIN:-340}; COLLECT_EVERY_MIN=${COLLECT_EVERY_MIN:-10}
case "$PODS" in ''|*[!0-9]*) echo "PODS must be a number"; exit 1;; esac
echo "$HOURS $MAX_RATE $BUDGET $STOP_MARGIN_MIN $MIN_VCPU" | grep -Eq '^[0-9.]+ [0-9.]+ [0-9.]+ [0-9]+ [0-9]+$' || { echo "pilot.conf: bad number"; exit 1; }
case "$LIST" in data/lists/*.txt) [ -f "$LIST" ] || { echo "no $LIST"; exit 1; };; *) echo "LIST must be data/lists/*.txt"; exit 1;; esac
case "$STAGE$MODE${PIPELINE:-v1}" in *[!A-Za-z0-9_]*) echo "STAGE/MODE/PIPELINE: letters, digits, _ only"; exit 1;; esac
echo "Runpod: $(rp_balance)"
res_setup
LEDGER=res/ledger.csv
[ -f "$LEDGER" ] || echo "utc,stage,pod,id,gpu,rate,hours,reserved,tag,commit" > "$LEDGER"
reserved() { awk -F, -v t="$BUDGET_TAG" 'NR > 1 && $9 == t { s += $8 } END { printf "%.2f", s + 0 }' "$LEDGER"; }
ledger() { # ledger NAME ID GPU RATE HOURS [RESERVED] -> 0 only when the row is pushed
  echo "$(date -u +%FT%TZ),$STAGE,$1,$2,$3,$4,$5,${6:-$(echo "$4 * $5" | bc -l | xargs printf %.3f)},$BUDGET_TAG,${GITHUB_SHA:-unknown}" >> "$LEDGER"
  res_push "ledger: $1 $2"; }
SHA=${GITHUB_SHA:?}; REPO=${GITHUB_REPOSITORY:-nichher/kepler-tps-rewrite}
grep -E '^[0-9]+$' "$LIST" | sed -E 's/^0+([0-9])/\1/' | awk '!seen[$0]++' > /tmp/canon.txt
NSH=$(( $(wc -l < /tmp/canon.txt) < PODS ? $(wc -l < /tmp/canon.txt) : PODS ))
META="$STAGE $LIST $PODS"
# shards.conf: what each pod of this stage searches (collect.sh lists a lost pod's stars from it)
mkdir -p "res/results/$STAGE"
if [ -f "res/results/$STAGE/shards.conf" ] && [ "$(sed -n 1p "res/results/$STAGE/shards.conf")" != "LIST=$LIST PODS=$PODS" ]; then
  echo "results/$STAGE/shards.conf says '$(sed -n 1p "res/results/$STAGE/shards.conf")': a stage keeps its LIST and PODS"; exit 1; fi
printf 'LIST=%s PODS=%s\ncommit %s\n' "$LIST" "$PODS" "$SHA" > "res/results/$STAGE/shards.conf"
res_push "shards: $STAGE" || { echo "cannot push results/$STAGE/shards.conf: not launching"; exit 1; }
# Each pod fetches this commit from GitHub itself (public repo) and cuts its own shard of LIST the same way
# (canonical, de-duplicated, line i -> shard i % PODS), writes /root/shard.meta, starts scripts/pilot_pod_run.sh
# and keeps the pod alive until the collector writes /root/collected (30 min after start if the runner never
# started, 30 min after a failed run; stopAt is the hard limit).
podcmd() { # podcmd SHARD STOP_NEW
  local envs; envs=$(printf '%s\n' ${POD_ENV:-} "KR_COMMIT=$SHA" | base64 -w0)
  cat <<EOS
s=\$(date +%s); exec > /root/boot.log 2>&1
echo '$META $1 $SHA' > /root/shard.meta
( command -v curl >/dev/null || { apt-get update -q && apt-get install -y -q curl ca-certificates; } ) >/dev/null 2>&1
mkdir -p /root/kepler && cd /root/kepler && for i in 1 2 3 4 5; do curl -fsSL --retry 3 -o /root/src.tgz 'https://codeload.github.com/$REPO/tar.gz/$SHA' && tar xzf /root/src.tgz --strip-components=1 && break; echo "fetch \$i failed"; sleep 20; done
if [ -f scripts/pilot_pod_run.sh ]; then
  grep -E '^[0-9]+\$' '$LIST' | sed -E 's/^0+([0-9])/\1/' | awk '!seen[\$0]++' | awk -v p=$PODS -v k=$1 '(NR - 1) % p == k' > stars.txt
  echo $envs | base64 -d > pod.env; echo "shard $1: \$(wc -l < stars.txt) stars"
  nohup bash scripts/pilot_pod_run.sh stars.txt $MODE ${PIPELINE:-v1} $2 0 > /root/run.log 2>&1 &
fi
while [ ! -f /root/collected ]; do now=\$(date +%s); if [ ! -f /root/started ] && [ \$((now - s)) -gt 1800 ]; then break; fi; if [ -f /root/done ] && [ "\$(cat /root/exit_status 2>/dev/null)" != 0 ] && [ \$((now - \$(stat -c %Y /root/done))) -gt 1800 ]; then break; fi; sleep 60; done
EOS
}
# offers in order of preference (all Ampere, sm_86, the build tested on 2026-12-15):
# A5000 first ($0.27/hr community, measured against the 3090 in this stage), then the 3090.
# No RTX 4090 (kfold_cuda_screen.cu failed to build on every 4090 pod on 2026-12-15) and no A4000 (16 GB,
# about half a 3090's cores: slower per dollar).
SPECS=("COMMUNITY|NVIDIA RTX A5000" "COMMUNITY|NVIDIA GeForce RTX 3090" "SECURE|NVIDIA RTX A5000"
       "SECURE|NVIDIA GeForce RTX 3090" "COMMUNITY|NVIDIA RTX A4500" "SECURE|NVIDIA RTX A4500"
       "COMMUNITY|NVIDIA GeForce RTX 3090 Ti")
declare -A POD TRIES BORN RATE GPUN SKIP OK HAVE KEPT DEAD; NOBUDGET=0
stage_pods() { rp_pods | awk -v p="kepler-pilot-$STAGE-" 'index($2, p) == 1'; }
create() { # create SHARD: first offer that is in stock, within MAX_RATE and budget. 0 created, 1 none, 2 stop launching
  local k=$1 name="kepler-pilot-$STAGE-$1" vc spec cloud gpu stop stop_new body pod id rate a got
  for vc in $MIN_VCPU 8; do
    for spec in "${SPECS[@]}"; do
      [ -n "${SKIP[$k|$spec]:-}" ] && continue
      IFS='|' read -r cloud gpu <<< "$spec"
      if [ "$(echo "$(reserved) + $MAX_RATE * $HOURS > $BUDGET" | bc)" = 1 ]; then
        echo "budget: \$$(reserved) of \$$BUDGET reserved under '$BUDGET_TAG'; not launching $name"; return 2; fi
      stop=$(date -u -d "+$(echo "$HOURS * 60" | bc | cut -d. -f1) min" +%Y-%m-%dT%H:%M:%SZ); stop_new=$(( $(date -d "$stop" +%s) - STOP_MARGIN_MIN * 60 ))
      a=$(jq -cn --arg c "$(podcmd "$k" "$stop_new")" '{entrypoint:["/bin/bash","-c"], cmd:[$c]}')
      body=$(jq -n --arg n "$name" --arg g "$gpu" --arg s "$stop" --arg cl "$cloud" --arg a "$a" --argjson vc "$vc" \
        '{name:$n, cloud:$cl, gpu:{id:$g, count:1, minVcpuCountPerGpu:$vc, minRamPerGpu:32}, image:"nvidia/cuda:12.6.3-devel-ubuntu24.04",
          args:$a, disk:40, stopAt:$s, restarts:{policy:"NEVER", terminateOnExit:true}}')
      pod=$(curl -s -m 60 -X POST -H "Authorization: Bearer $KEY" -H 'Content-Type: application/json' -d "$body" "$API/pods")
      id=$(echo "$pod" | jq -r '.id // empty' 2>/dev/null)
      if [ -z "$id" ] && ! echo "$pod" | jq -e '.detail // .message // .error' >/dev/null 2>&1; then
        # no answer we can read (timeout, cut connection): the pod may exist anyway. Look it up by name.
        sleep 20; got=$(stage_pods) || { echo "  $name: create unanswered and the pod list fails: stopping launches"; return 2; }
        id=$(echo "$got" | awk -v n="$name" '$2 == n { print $1; exit }')
        [ -n "$id" ] && { echo "  $name: create unanswered, found $id by name: adopting"; pod=$(echo "$got" | awk -v i="$id" '$1 == i { print "{\"costPerHr\":\"" $3 "\"}" }'); }
      fi
      [ -n "$id" ] || { echo "  $name: $cloud $gpu (>= $vc vCPU): $(echo "$pod" | jq -r '.detail // .message // .' 2>/dev/null | head -c 120)"; continue; }
      rate=$(echo "$pod" | jq -r '.costPerHr // .cost // empty' 2>/dev/null)
      if ! echo "$rate" | grep -Eq '^[0-9]*\.?[0-9]+$' || [ "$(echo "$rate > $MAX_RATE" | bc)" = 1 ] || [ "$(echo "$rate <= 0" | bc)" = 1 ]; then
        echo "  $name: $cloud $gpu at \$${rate:-?}/hr is not within MAX_RATE \$$MAX_RATE: deleting"
        rp_del "$id" > /dev/null || { echo "  DELETE NOT CONFIRMED: $id; shard $k is not retried"; DEAD[$k]=1; return 1; }
        SKIP[$k|$spec]=1; continue; fi
      POD[$k]=$id; RATE[$k]=$rate; GPUN[$k]="$gpu"; BORN[$k]=$(date +%s); TRIES[$k]=$(( ${TRIES[$k]:-0} + 1 ))
      SKIP[$k|$spec]=1   # a replacement for this shard tries the next offer first
      echo "pod $name = $id ($cloud $gpu, \$$rate/hr, try ${TRIES[$k]}), stops by $stop"
      if ! ledger "$name" "$id" "$gpu" "$rate" "$HOURS"; then
        echo "  ledger push failed: deleting $id and launching nothing more"
        rp_del "$id" > /dev/null || echo "  DELETE NOT CONFIRMED: $id"; unset "POD[$k]"; return 2; fi
      return 0
    done
  done
  echo "pod $name: no offer in stock (tried again every 5 min)"; return 1
}
release() { # release SHARD: delete a pod that failed to start; give back the unused reservation only once deleted
  local k=$1 h; h=$(echo "scale=3; ($(date +%s) - ${BORN[$k]}) / 3600 + 0.05" | bc)
  if rp_del "${POD[$k]}" > /dev/null; then
    ledger "kepler-pilot-$STAGE-$k" "${POD[$k]}" "${GPUN[$k]}" "${RATE[$k]}" 0 "$(echo "${RATE[$k]} * ($h - $HOURS)" | bc -l | xargs printf %.3f)" \
      || echo "  ledger correction not pushed (the reservation stays counted)"
  else echo "  DELETE NOT CONFIRMED: ${POD[$k]}; shard $k is not replaced (no second pod beside it)"; DEAD[$k]=1; fi
  unset "POD[$k]"
}
# shards that already have a pod (an earlier launch of this STAGE): keep the ones started for this LIST and
# PODS, replace the rest
pods=$(stage_pods) || { echo "cannot list pods: not launching"; exit 1; }
while read -r id name _; do [ -n "$id" ] && HAVE[${name##*-}]=$id; done <<< "$pods"
for k in $(seq 0 $((NSH - 1))); do
  if [ -n "${HAVE[$k]:-}" ]; then
    st=""; for i in 1 2 3 4; do   # an exec can fail for a moment: never delete a running pod on one missed answer
      st=$(rp_ex "${HAVE[$k]}" 'if [ -f /root/started ]; then echo "yes $(cut -d" " -f1-4 /root/shard.meta 2>/dev/null)"; else echo no; fi' | jq -r '.stdout // empty' 2>/dev/null | tr -d '\n')
      [ -n "$st" ] && break; sleep 15; done
    case "$st" in
      "yes $META $k") echo "kepler-pilot-$STAGE-$k: ${HAVE[$k]} already running, kept"; KEPT[$k]=1; continue;;
      yes*) echo "kepler-pilot-$STAGE-$k: ${HAVE[$k]} runs another split ('${st#yes }'): left alone, shard not launched"; KEPT[$k]=1; continue;;
      no) echo "kepler-pilot-$STAGE-$k: ${HAVE[$k]} never started: deleting"
          rp_del "${HAVE[$k]}" > /dev/null || { echo "  DELETE NOT CONFIRMED: shard $k skipped"; KEPT[$k]=1; continue; };;
      *) echo "kepler-pilot-$STAGE-$k: ${HAVE[$k]} not answering: kept (the collector will see)"; KEPT[$k]=1; continue;;
    esac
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
    [ -n "${KEPT[$k]:-}" ] || [ -n "${POD[$k]:-}" ] || [ -n "${DEAD[$k]:-}" ] || [ "${TRIES[$k]:-0}" -ge "$MAX_TRIES" ] || [ "$NOBUDGET" = 1 ] && continue
    pending=1
    if [ $(( $(date +%s) - last_fill )) -ge 300 ]; then create "$k"; [ $? = 2 ] && NOBUDGET=1; fi
  done
  [ $(( $(date +%s) - last_fill )) -ge 300 ] && last_fill=$(date +%s)
  for k in "${!POD[@]}"; do
    [ -n "${OK[$k]:-}" ] && continue
    pending=1; age=$(( $(date +%s) - BORN[$k] ))
    # done is checked first: a runner that wrote /root/searching and then failed counts as failed
    r=$(rp_ex "${POD[$k]}" 'if [ -f /root/done ] && [ "$(cat /root/exit_status 2>/dev/null)" != 0 ]; then echo "failed $(cat /root/exit_status) $(tail -n 3 /root/run.log | tr "\n" " ")"; elif [ -f /root/searching ] || [ -f /root/done ]; then echo searching; elif [ -f /root/started ]; then echo setup; else echo "boot $(tail -n 2 /root/boot.log 2>/dev/null | tr "\n" " ")"; fi' | jq -r '.stdout // empty' 2>/dev/null | tr -d '\n')
    case "$r" in
      searching*) OK[$k]=1; echo "$(date -u +%T) kepler-pilot-$STAGE-$k ${POD[$k]} (${GPUN[$k]}): searching after $((age / 60)) min";;
      failed*|"")
        if [ -n "$r" ] || [ "$age" -gt 1200 ]; then
          echo "$(date -u +%T) kepler-pilot-$STAGE-$k ${POD[$k]} (${GPUN[$k]}): ${r:-no answer for $((age / 60)) min}: replacing"
          release "$k"; [ -z "${DEAD[$k]:-}" ] && [ "${TRIES[$k]}" -lt "$MAX_TRIES" ] && [ "$NOBUDGET" = 0 ] && { create "$k"; [ $? = 2 ] && NOBUDGET=1; }
        fi;;
      *)
        if [ "$age" -gt 2700 ]; then
          echo "$(date -u +%T) kepler-pilot-$STAGE-$k ${POD[$k]}: still '$r' after 45 min: replacing"
          release "$k"; [ -z "${DEAD[$k]:-}" ] && [ "${TRIES[$k]}" -lt "$MAX_TRIES" ] && [ "$NOBUDGET" = 0 ] && { create "$k"; [ $? = 2 ] && NOBUDGET=1; }
        fi;;
    esac
  done
  [ "$pending" = 0 ] && break
  sleep 60
done
n=0; for k in "${!OK[@]}"; do n=$((n + 1)); done
echo "$n new pods searching (plus any kept from an earlier launch); reserved \$$(reserved) of \$$BUDGET under '$BUDGET_TAG'"
for k in "${!POD[@]}"; do [ -n "${OK[$k]:-}" ] || echo "  kepler-pilot-$STAGE-$k ${POD[$k]}: not confirmed yet (left running; the collector handles it)"; done
# collect: every COLLECT_EVERY_MIN until no pod of this stage is left, or the job's time is nearly up
while :; do
  left=$(stage_pods) || { echo "pod list failed; trying again"; left=x; }
  [ -z "$left" ] && { echo "no $STAGE pods left: all collected"; break; }
  [ $(( ($(date +%s) - T0) / 60 + COLLECT_EVERY_MIN + 20 )) -lt "$JOB_MIN" ] || { echo "job time nearly up with pods left"; break; }
  sleep $((COLLECT_EVERY_MIN * 60))
  echo "======== collect $(date -u +%T)"
  ( rm -rf res; git worktree prune; ONLY_STAGE=$STAGE bash scripts/collect.sh ) || echo "collect round not clean (retried next round)"
  # KILL_TRIAL_MIN (gate G2 of docs/bigrun_plan.md, the ~$1 two-pod trial only): once, after that many minutes and at
  # least one collect round, delete the stage's pod for shard 1 WITHOUT collecting it first, as a lost host would
  # vanish. The trial passes when the stage-level retry list (scripts/stage_missing.sh) holds exactly the sources
  # without a verified result, the other pod's batches all verified, and nothing was searched twice.
  if [ -n "${KILL_TRIAL_MIN:-}" ] && [ -z "${KILLED:-}" ] && [ $(( ($(date +%s) - T0) / 60 )) -ge "$KILL_TRIAL_MIN" ]; then
    kid=$(stage_pods 2>/dev/null | awk -v n="kepler-pilot-$STAGE-1" '$2 == n { print $1; exit }')
    if [ -n "$kid" ]; then echo "KILL TRIAL: deleting kepler-pilot-$STAGE-1 ($kid) uncollected"; rp_del "$kid" && KILLED=$kid; fi
  fi
done
# stage-level retry list: also covers a pod that vanished (lost host, kill trial) before its shard was listed
( rm -rf res; git worktree prune; res_setup && bash scripts/stage_missing.sh "$STAGE" && res_push "stage $STAGE missing_all" ) \
  || echo "stage-level retry list not written (run scripts/stage_missing.sh $STAGE on branch pilot-results)"
[ -n "${KILLED:-}" ] && echo "KILL TRIAL: pod $KILLED deleted mid-run; check results/$STAGE/missing_all.txt against its shard"
left=$(stage_pods 2>/dev/null || echo x)
if [ -n "$left" ]; then
  # hand over to the scheduled collector at once (a workflow_dispatch from this job's token does start it)
  curl -s -o /dev/null -w "dispatch collector: HTTP %{http_code}\n" -X POST -H "Authorization: Bearer ${GITHUB_TOKEN:-}" \
    -H 'Accept: application/vnd.github+json' "https://api.github.com/repos/$REPO/actions/workflows/runpod-collect-scheduled.yml/dispatches" -d '{"ref":"main"}'
fi
[ "$n" -gt 0 ] || [ "${#HAVE[@]}" -gt 0 ]
