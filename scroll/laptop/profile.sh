#!/usr/bin/env bash
# Where the time goes in old and new vc_gen_normalgrids, XY and XZ layer.
#   ./profile.sh [WORKDIR]     needs build.sh and one bench.py run (for the data)
# THREADS=8 BUDGET=2000. Writes WORKDIR/profile.md. Changes nothing on the system:
# if perf is missing or blocked it prints the line to run once and stops.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
work="${1:-$HOME/ng_bench}"
threads="${THREADS:-8}" budget="${BUDGET:-2000}"
perf=""
# WSL kernels have no matching linux-tools package, so also try every installed perf.
for p in "$(command -v perf || true)" /usr/lib/linux-tools/*/perf /usr/lib/linux-tools-*/perf; do
    if [[ -x "$p" ]] && "$p" version >/dev/null 2>&1; then perf="$p"; break; fi
done
if [[ -z "$perf" ]]; then
    echo "perf is missing. Run once:  sudo apt-get install -y linux-tools-generic" >&2; exit 1
fi
tmp="$(mktemp -d)"; trap 'rm -rf "$tmp"' EXIT
event=""
for e in cycles:u cpu-clock:u; do
    if "$perf" record -q -e "$e" -o "$tmp/t" -- true >/dev/null 2>&1 &&
       "$perf" script -i "$tmp/t" -F ip 2>/dev/null | grep -q .; then event="${e%:u}"; break; fi
done
if [[ -z "$event" ]]; then
    echo "The kernel blocks perf (perf_event_paranoid=$(cat /proc/sys/kernel/perf_event_paranoid)). Run once:" >&2
    echo "  sudo sysctl kernel.perf_event_paranoid=1" >&2; exit 1
fi
# Kernel samples (page faults, file reads) need paranoid <= 1; without them they are counted from rusage.
"$perf" record -q -e "$event" -o "$tmp/t" -- true >/dev/null 2>&1 || event="$event:u"
echo "using $perf, event $event"
exec python3 "$here/prof_report.py" --perf "$perf" --event "$event" --work "$work" \
    --threads "$threads" --budget "$budget" "${@:2}"
