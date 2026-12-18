#!/bin/bash
# Rent one Vast.ai machine of GPU type $1, run scripts/gpu_test.sh on it over SSH, print its output,
# destroy the machine (trap; plus the machine's own self-destroy guard after GT_HOURS).
# GT_HOURS (default 3, read by scripts/bigrun_gate.sh too: the gate prices exactly this horizon) is the self-destroy guard;
# the test itself must end 40 min before it (boot is <= 25 min, then copy-back): timeout GT_HOURS*3600-2400 s.
set -u -o pipefail
. "$(dirname "$0")/bigrun_lib.sh"   # V (timeout around every vastai call), br_mark_unconfirmed
GT_HOURS=${GT_HOURS:-3}; STAGE=${STAGE:-gputest}; export BR_MARK_DIR=res/results/$STAGE; mkdir -p "$BR_MARK_DIR"
GT_GUARD_S=$(printf %.0f "$(echo "$GT_HOURS * 3600" | bc -l)"); GT_TEST_S=$(( GT_GUARD_S - 2400 ))
[ "$GT_TEST_S" -ge 1200 ] || { echo "GT_HOURS=$GT_HOURS is too short for a test"; exit 2; }
GT_POLLS=$(( GT_TEST_S / 60 + 5 ))
GPU=$1; RANK=${2:-0}; LABEL="${KLAB:-kepler}-gputest-$(echo "$GPU" | tr 'A-Z_' 'a-z-')-$RANK"
log() { echo "[$LABEL] $*"; }
# --storage 30 (the disk rented below): dph_total then includes storage, so MAX_RATE is an all-in cap (bigrun spend gate)
offer=$(V search offers "num_gpus=1 gpu_name=$GPU cpu_cores_effective>=${MIN_CPU:-8} cuda_vers>=12.6 reliability>0.97 inet_down>=200 disk_space>=30 dph_total<=${MAX_RATE:-0.45} verified=true rentable=true" --storage 30 -o 'dph_total' --raw | jq -c "[.[] | select((.public_ipaddr // \"\") as \$ip | (\"${SKIP_IPS:-137.175.22.196 38.34.175.110}\" | split(\" \") | index(\$ip)) | not)] | .[$RANK] // empty")
[ -n "$offer" ] || { log "no offer"; exit 2; }
oid=$(echo "$offer" | jq -r .id); log "offer $oid \$$(echo "$offer" | jq -r '.dph_total | . * 1000 | round / 1000')/h"
guard="(sleep $GT_GUARD_S; curl -sSf --max-time 30 -X DELETE -H \"Authorization: Bearer \$CONTAINER_API_KEY\" https://console.vast.ai/api/v0/instances/\$CONTAINER_ID/) > /root/guard.log 2>&1 &"
iid=$(V create instance "$oid" --image nvidia/cuda:12.6.3-devel-ubuntu24.04 --disk 30 --ssh --direct --label "$LABEL" --onstart-cmd "$guard" --raw | jq -r '.new_contract // empty')
[ -n "$iid" ] || { log "create failed"; exit 2; }
destroy() {   # bounded; confirmed against the instance list; a loud marker under res/results/$STAGE/ if not (cleanup retries)
  local t js rc=2
  log "destroying $iid"
  for t in 1 2 3; do
    VAST_TIMEOUT=45 V destroy instance "$iid" -y >/dev/null 2>&1 || VAST_TIMEOUT=45 V destroy instance "$iid" >/dev/null 2>&1
    sleep 10
    if js=$(VAST_TIMEOUT=45 V show instances --raw 2>/dev/null) && echo "$js" | jq -e 'type == "array"' >/dev/null 2>&1; then
      if echo "$js" | jq -e --argjson i "$iid" 'any(.[]; .id == $i)' >/dev/null 2>&1; then rc=0; else log "destroyed $iid (confirmed)"; return 0; fi
    else rc=2; fi
  done
  br_mark_unconfirmed "$LABEL" "$iid" "destroy unconfirmed (list read rc $rc)"
}
trap destroy EXIT
S=""
for i in $(seq 150); do   # <= 25 min
  st=$(V show instance "$iid" --raw 2>/dev/null | jq -r '.actual_status // empty')
  if [ "$st" = running ]; then
    [ "${attached:-}" ] || { V attach ssh "$iid" "$(cat ~/.ssh/id_ed25519.pub)" > /dev/null 2>&1; attached=1; sleep 5; }
    url=$(V ssh-url "$iid" 2>/dev/null | tail -1); h=$(echo "$url" | sed -E 's#ssh://([^@]+)@([^:]+):([0-9]+).*#\1@\2#'); p=$(echo "$url" | sed -E 's#.*:([0-9]+)$#\1#')
    timeout 30 ssh -o StrictHostKeyChecking=no -o ConnectTimeout=10 -o BatchMode=yes -p "$p" "$h" true 2>/dev/null && { S=$h; P=$p; break; }
  fi
  sleep 10
done
[ -n "$S" ] || { log "never reachable (status ${st:-?}; $(V ssh-url "$iid" 2>&1 | tail -1); $(timeout 30 ssh -o StrictHostKeyChecking=no -o ConnectTimeout=10 -o BatchMode=yes -p "${p:-22}" "${h:-x}" true 2>&1 | tail -1))"; exit 3; }
git archive --format=tar.gz -o /tmp/$LABEL.tgz HEAD
for t in 1 2 3; do timeout 300 scp -q -o StrictHostKeyChecking=no -P "$P" /tmp/$LABEL.tgz "$S:/root/src.tgz" && break; sleep 20; done
# run detached on the machine; poll with short connections so a dropped SSH session does not lose the run
SSHQ="timeout 120 ssh -o StrictHostKeyChecking=no -o ConnectTimeout=20 -o ServerAliveInterval=15 -p $P $S"
$SSHQ "mkdir -p /root/k && cd /root/k && tar xzf /root/src.tgz && (nohup bash -c 'timeout $GT_TEST_S bash ${TEST_SCRIPT:-scripts/gpu_test.sh}; touch /root/test.done' > /root/test.log 2>&1 &)" || log "start failed"
for i in $(seq $GT_POLLS); do
  sleep 60
  $SSHQ "test -f /root/test.done" 2>/dev/null && break
done
for t in 1 2 3 4 5; do $SSHQ "cat /root/test.log" 2>/dev/null > /tmp/$LABEL.out && break; sleep 20; done
sed "s/^/[$LABEL] /" /tmp/$LABEL.out
