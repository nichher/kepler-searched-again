#!/usr/bin/env bash
# Line test calibration on one fresh Ubuntu 24.04 machine, as root. LIMIT_HOURS=1.6 bash cal/vm_cal.sh
# /root/results is PUBLIC (copied every 90 s, then an artifact): counts and percentages only.
set -uo pipefail
here="$(cd "$(dirname "$0")" && pwd)"; R=/root/results; mkdir -p "$R/logs" /root/priv /srv/fw; chmod 700 /root/priv; limit="${LIMIT_HOURS:-1.6}"; end=$(( $(date +%s) + $(awk "BEGIN{print int($limit*3600)}") ))
export F_OUT=$R F_PRIV=/root/priv F_WORK=/srv/fw PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
say() { echo "$(date -u +%H:%M:%SZ) $*" | tee -a "$R/STATUS.txt"; }
step() { local n="$1" m="$2" left c t0; shift 2; left=$(( end - $(date +%s) )); (( left < 90 )) && { say "SKIPPED $n: time"; return 1; }; (( m * 60 < left )) && left=$(( m * 60 )); t0=$(date +%s)
    timeout -k 30 "$left" "$@" > "$R/logs/$n.log" 2>&1; c=$?; (( c == 0 )) && say "OK $n, $(( $(date +%s) - t0 )) s" || say "FAILED $n (exit $c) after $(( $(date +%s) - t0 )) s"; return $c; }
trap 'cp "$R/STATUS.txt" "$R/SUMMARY.md"' EXIT
{ date -u; lscpu | head -20; free -h; df -h / /srv; } > "$R/machine.txt" 2>&1
( cd "$here" && sha256sum -c RULES_CAL.sha256 ) || { say "STOP: rules or code changed"; exit 1; }
if env | grep -qiE 'api_key|token|secret|passw'; then say "STOP: something secret in the environment"; exit 1; fi
if ls /root/.ssh/id_* >/dev/null 2>&1; then say "STOP: a private ssh key is on this machine"; exit 1; fi
export DEBIAN_FRONTEND=noninteractive
step packages 15 bash -c "apt-get update -q && apt-get install -y -q --no-install-recommends python3-venv git ca-certificates gcc libc6-dev util-linux openssl" || exit 1
step python 8 bash -c "python3 -m venv --copies /opt/v && /opt/v/bin/pip install -q --only-binary=:all: -r '$here/requirements.txt' && mkdir -p /opt/find && cp '$here/decode.py' /opt/find/ && chmod -R a+rX /opt/v /opt/find" || exit 1
P=/opt/v/bin/python; cd "$here"; id vcdec >/dev/null 2>&1 || useradd --system --no-create-home --shell /usr/sbin/nologin vcdec
step selftest 10 "$P" test_cal.py || exit 1
step sandbox 1 bash -c 'unshare -n setpriv --reuid=vcdec --regid=vcdec --clear-groups --no-new-privs --bounding-set=-all env -i PATH=/usr/bin:/bin bash -c "! timeout 5 bash -c \"exec 3<>/dev/tcp/1.1.1.1/443\" 2>/dev/null && ! ls /root 2>/dev/null && echo sandbox holds"' || { say "STOP: sandbox leaks"; exit 1; }
step argus 60 "$P" run.py argus                      # needs no third-party decoder: the main answer comes first
if step decoder 5 bash "$here/build_decoder.sh" /srv/vc; then step ink96 40 "$P" run.py ink96; step tall 50 "$P" run.py tall; else say "ink96 not tested: decoder not built"; fi
say "ended"
