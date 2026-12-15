#!/bin/bash
# GPU-pod timing of the KBonus path (started by .github/workflows/kbonus-bench.yml): the first N sources of
# KB_LIST through scripts/pilot_pod_run.sh (pipeline kbonus: same setup, C gap-fill unit gate and GPU fold
# check as the main run), new sources started for BENCH_MIN minutes, then a timing summary.
# Usage: kbonus_pod_bench.sh [N] [BENCH_MIN]     env: KB_LIST, KB_FLUX, POD_EXTRA_ENV ("K=V K=V")
cd /root/kepler || exit 1
N=${1:-200}; MIN=${2:-20}
export KB_LIST=${KB_LIST:-data/lists/kbonus_pilot.txt} KB_FLUX=${KB_FLUX:-psf} KB_CACHE=none
for kv in ${POD_EXTRA_ENV:-}; do export "$kv"; done
grep -v '^#' "$KB_LIST" | awk -v n="$N" 'NR <= n { print $1 }' > /root/bench_list.txt
T0=$(date +%s)
# setup (apt, NASA code, builds, unit gate) is inside pilot_pod_run.sh: the clock for STOP_NEW starts after it,
# so pass a far STOP_NEW and let the watcher below set the real one once the first star starts
bash scripts/pilot_pod_run.sh /root/bench_list.txt c kbonus 0 > /root/pod_run.log 2>&1 &
PR=$!
while kill -0 $PR 2>/dev/null && ! ls /root/work 2>/dev/null | grep -q .; do sleep 5; done
TS=$(date +%s); echo "setup $((TS - T0)) s"
# stop starting new sources after MIN minutes: pilot_pod_run.sh's xargs keeps going, so kill it and let
# running stars finish (they are children; wait for their result files)
sleep $((MIN * 60)); pkill -f "xargs -P" ; sleep 1
while pgrep -f "search_star.sh" >/dev/null; do sleep 5; done
TE=$(date +%s)
echo "bench window $((TE - TS)) s"
grep -h "^CPU allowance\|^NVIDIA\|unit check exit" /root/pod_run.log | head -5
nvidia-smi --query-gpu=name --format=csv,noheader
python3 - "$TS" "$TE" <<'PY'
import glob, re, statistics as st, sys
ts, te = float(sys.argv[1]), float(sys.argv[2])
ok = fail = 0; d = {'download': [], 'stitch': [], 'search': []}; fails = {}
for fn in glob.glob('/root/out/stars/*.txt'):
    line = open(fn).readline().split()
    if len(line) < 3: continue
    if line[2] == 'ok':
        ok += 1
        for k in d:
            if k in line: d[k].append(float(line[line.index(k) + 1]))
    else:
        fail += 1; fails[' '.join(line[2:4])] = fails.get(' '.join(line[2:4]), 0) + 1
hrs = (te - ts) / 3600
print(f'sources ok {ok} fail {fail} {fails}; window {hrs*60:.1f} min -> {ok/hrs:.0f} sources/hour')
for k, v in d.items():
    if v: print(f'{k:8s} median {st.median(v):6.1f} s  p90 {sorted(v)[int(0.9*len(v))]:6.1f} s  sum {sum(v)/60:6.1f} min')
PY
grep -h "seconds" /root/out/stars/*.txt 2>/dev/null | head -0
for f in $(ls /root/out/stars/*.txt | head -3); do head -1 $f | cut -c1-400; done
touch /root/bench_done
