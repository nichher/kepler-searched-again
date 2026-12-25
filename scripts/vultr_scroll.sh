#!/bin/bash
# vultr_scroll.sh start|poll|fetch  -- runs scroll/laptop/vm_all.sh (Vesuvius Challenge: normal-grid tool, old against new)
# on the VM made by vultr_cmb.sh create (VM_IP, KILL_AT come from there). ssh only; the Vultr key is not needed here.
set -uo pipefail
T=${RUNNER_TEMP:-/tmp}; KEYF=$T/kr_vm_key; O=res/scroll; mkdir -p "$O"
SSHO=(-i "$KEYF" -o BatchMode=yes -o StrictHostKeyChecking=accept-new -o UserKnownHostsFile="$T/kr_known_hosts"
      -o ConnectTimeout=20 -o ServerAliveInterval=30 -o ServerAliveCountMax=4 -o LogLevel=ERROR)
vm() { timeout "${TMO:-60}" ssh "${SSHO[@]}" "root@$VM_IP" "$@"; }
pull() { TMO=200 vm 'cd /root/results 2>/dev/null && tar czf - .' > "$T/r.tgz" 2>/dev/null && tar xzf "$T/r.tgz" -C "$O" 2>/dev/null; }
case "${1:-}" in
start)
  [ -n "${VM_IP:-}" ] || { echo "no VM"; exit 1; }
  tar czf "$T/b.tgz" -C scroll laptop
  timeout 300 scp -q "${SSHO[@]}" "$T/b.tgz" "root@$VM_IP:/root/b.tgz" || { echo "upload failed"; exit 1; }
  left=$(( KILL_AT - $(date +%s) - 900 )); h=$(awk -v s="$left" 'BEGIN { printf "%.2f", s / 3600 }')
  echo "time limit for the script: $h h"
  # cloud-init may still hold the package lock on a new machine
  vm "timeout 50 cloud-init status --wait >/dev/null 2>&1; echo 'DPkg::Lock::Timeout \"900\";' > /etc/apt/apt.conf.d/99lock; cd /root && tar xzf b.tgz && (LIMIT_HOURS=$h setsid nohup bash laptop/vm_all.sh > /root/vm_all.log 2>&1 < /dev/null; echo \$? > /root/vm_done) > /dev/null 2>&1 < /dev/null & sleep 2; echo started";;
poll)
  [ -n "${VM_IP:-}" ] || exit 0
  seen=0; miss=0
  while [ "$(date +%s)" -lt $(( KILL_AT - 600 )) ]; do
    if pull; then miss=0; n=$(wc -l < "$O/STATUS.txt" 2>/dev/null || echo 0)
      [ "$n" -gt "$seen" ] && { tail -n +$((seen + 1)) "$O/STATUS.txt"; seen=$n; }
    else miss=$((miss + 1)); echo "$(date -u +%T) no results over ssh ($miss)"; [ "$miss" -ge 10 ] && exit 1; fi
    vm 'test -f /root/vm_done' 2>/dev/null && { echo "script ended"; break; }
    sleep 90
  done;;
fetch)
  [ -n "${VM_IP:-}" ] || exit 0
  pull || echo "last pull failed (earlier state kept)"
  TMO=60 vm 'tail -c 60000 /root/vm_all.log' > "$O/vm_all.log" 2>/dev/null
  cat "$O/STATUS.txt" 2>/dev/null; for f in "$O"/*.md; do [ -f "$f" ] && { echo "== $f"; head -c 6000 "$f"; }; done; exit 0;;
*) echo "usage: $0 start|poll|fetch"; exit 1;;
esac
