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
  tar czf "$T/b.tgz" -C scroll laptop patches story
  timeout 300 scp -q "${SSHO[@]}" "$T/b.tgz" "root@$VM_IP:/root/b.tgz" || { echo "upload failed"; exit 1; }
  left=$(( KILL_AT - $(date +%s) - 900 )); h=$(awk -v s="$left" 'BEGIN { printf "%.2f", s / 3600 }')
  echo "time limit for the script: $h h"
  # cloud-init may still hold the package lock on a new machine: the launcher waits for it, detached from ssh
  cat > "$T/go.sh" <<GO
#!/bin/bash
cd /root
timeout 600 cloud-init status --wait
echo 'DPkg::Lock::Timeout "900";' > /etc/apt/apt.conf.d/99lock
# apt must not restart network services on its own (run 51752034104: the VM went silent while packages were installed)
export NEEDRESTART_SUSPEND=1 NEEDRESTART_MODE=l
systemctl stop unattended-upgrades apt-daily.timer apt-daily-upgrade.timer 2>/dev/null
mkdir -p results
( bad=0; while sleep 30; do   # network watch: log what is wrong and mend it
    if timeout 10 bash -c 'exec 3<>/dev/tcp/archive.ubuntu.com/80' 2>/dev/null; then bad=0; else bad=\$((bad + 1))
      { date -u; ip -br addr; ip route; ufw status | head -5; uptime; free -m; systemctl --failed --no-legend; dmesg | tail -5; } >> results/network_trouble.txt 2>&1
      [ \$bad = 4 ] && { netplan apply; systemctl restart systemd-networkd ssh; } >> results/network_trouble.txt 2>&1
      [ \$bad = 12 ] && journalctl -n 300 --no-pager > results/journal.txt; fi; done ) &
tar xzf b.tgz && LIMIT_HOURS=$h bash story/vm_story.sh
echo \$? > /root/vm_done
GO
  timeout 60 scp -q "${SSHO[@]}" "$T/go.sh" "root@$VM_IP:/root/go.sh" || { echo "upload failed"; exit 1; }
  vm 'setsid nohup bash /root/go.sh > /root/vm_all.log 2>&1 < /dev/null & disown; echo started';;
poll)
  [ -n "${VM_IP:-}" ] || exit 0
  seen=0; miss=0; lastpull=0
  while [ "$(date +%s)" -lt $(( KILL_AT - 600 )) ]; do
    # a light look every 15 s, so that the moment of a loss is known; results every 90 s
    if now=$(TMO=25 vm 'echo "$(cut -d. -f1 /proc/uptime)s load $(cut -d" " -f1 /proc/loadavg), $(ps -eo comm --sort=-pcpu | sed -n 2p), $(tail -qn1 /root/results/STATUS.txt)"; test -f /root/vm_done && echo VM_DONE' 2>/dev/null); [ -n "$now" ]; then
      miss=0; last="$(date -u +%T) up $now"
      if [ $(( $(date +%s) - lastpull )) -ge 90 ]; then pull || echo "$(date -u +%T) pull failed"; lastpull=$(date +%s)
        n=$(wc -l < "$O/STATUS.txt" 2>/dev/null || echo 0); [ "$n" -gt "$seen" ] && { tail -n +$((seen + 1)) "$O/STATUS.txt"; seen=$n; }; fi
      case "$now" in *VM_DONE*) pull; echo "script ended"; break;; esac
    else miss=$((miss + 1)); [ "$miss" = 1 ] && echo "last sign of life: $last"
      echo "$(date -u +%T) no answer ($miss)"; [ "$miss" -ge 8 ] && exit 1; fi
    sleep 15
  done;;
fetch)
  [ -n "${VM_IP:-}" ] || exit 0
  pull || echo "last pull failed (earlier state kept)"
  TMO=60 vm 'tail -c 60000 /root/vm_all.log' > "$O/vm_all.log" 2>/dev/null
  cat "$O/STATUS.txt" 2>/dev/null; for f in "$O"/*.md; do [ -f "$f" ] && { echo "== $f"; head -c 6000 "$f"; }; done; exit 0;;
*) echo "usage: $0 start|poll|fetch"; exit 1;;
esac
