#!/bin/bash
# GPU test bench, run on a rented GPU machine from the repo root (scripts/vast_gpu_test.sh):
# builds the GPU tools, runs fold_gpu_check (Kahan and screening folds against the CPU reference),
# then times kr_search on a real star (Kepler-7 stitch dump in tests/data/k7_stitch, 14 DR25
# durations, KR_PASSES=1) with each fold and checks that their fold/tce lines agree, times the
# period-tiled screen (KR_SCREEN_TILE=4, 8, 16) against the untiled one, and compares one vs two
# concurrent searches on the GPU.
set -o pipefail
export DEBIAN_FRONTEND=noninteractive
apt-get update -q >/dev/null && apt-get install -y -q --no-install-recommends build-essential libfftw3-dev bc >/dev/null 2>&1
nvidia-smi --query-gpu=name,memory.total,clocks.max.sm --format=csv,noheader
mkdir -p build
gcc -O3 -march=native -fopenmp -c src/kfold.c -o build/kfold.o && gcc -O3 -march=native -c src/whiten.c -o build/whiten.o || exit 1
nvcc -O3 -std=c++17 -arch=native -Xcompiler -fopenmp tools/fold_gpu_check.cu src/kfold_cuda.cu src/kfold_cuda_screen.cu build/kfold.o -o build/fold_gpu_check -lgomp || exit 1
nvcc -O3 -std=c++17 -arch=native -Xcompiler -fopenmp tools/kr_search.cu src/kfold_cuda.cu src/kfold_cuda_screen.cu build/kfold.o build/whiten.o -o build/kr_search -lgomp -lfftw3 || exit 1
echo "== fold_gpu_check (default build)"; OMP_NUM_THREADS=4 ./build/fold_gpu_check; echo "exit $?"
export KR_PASSES=1 OMP_NUM_THREADS=1
fold_s() { grep '^star' "$1" | sed -E 's/.*fold_s ([0-9.]+).*/\1/'; }
KR_FOLD_SCREEN=0 ./build/kr_search tests/data/k7_stitch > /tmp/kahan.txt 2>/dev/null
echo "== Kepler-7, 14 durations, 1 pass: Kahan fold $(fold_s /tmp/kahan.txt) s"
grep -E '^(fold|best)' /tmp/kahan.txt | awk '{ $NF = ""; print }' > /tmp/ref.cmp
best=""; bestt=999
for v in "0 0 0 512" "4 0 0 512" "4 1 0 512" "4 1 2 512" "8 0 0 512" "8 1 0 512" "8 1 2 512" "8 1 0 256" "8 1 0 1024" "8 1 0 2048"; do
  set -- $v
  export KR_SCREEN_U=$1 KR_SCREEN_TABLE=$2 KR_SCREEN_POLICY=$3 KR_SCREEN_SMALL=$4
  ok=$(OMP_NUM_THREADS=4 ./build/fold_gpu_check 2>/dev/null | grep -c "bitwise (3 fixtures): 0 periods differ")
  t=999; for rep in 1 2; do ./build/kr_search tests/data/k7_stitch > /tmp/v.txt 2>/dev/null; x=$(fold_s /tmp/v.txt); t=$(echo "if ($x < $t) $x else $t" | bc); done
  grep -E '^(fold|best)' /tmp/v.txt | awk '{ $NF = ""; print }' > /tmp/v.cmp
  same=$(diff /tmp/ref.cmp /tmp/v.cmp | grep -c '^<')
  echo "   U=$1 TABLE=$2 POLICY=$3 SMALL=$4: fold $t s, exact-check $([ "$ok" = 1 ] && echo pass || echo FAIL), lines differing from Kahan (rounding expected): $same"
  if [ "$ok" = 1 ] && [ "$(echo "$t < $bestt" | bc)" = 1 ]; then bestt=$t; best="$v"; fi
done
echo "== best: U TABLE POLICY SMALL = $best, fold $bestt s per pass (Kahan $(fold_s /tmp/kahan.txt) s)"
set -- $best; export KR_SCREEN_U=$1 KR_SCREEN_TABLE=$2 KR_SCREEN_POLICY=$3 KR_SCREEN_SMALL=$4
# Period-tiled screen (KR_SCREEN_TILE=K periods per block, shared-memory windows reused across the K
# periods; U/TABLE/POLICY do not apply to it, SMALL does). Against the untiled screen with the same
# settings: fold seconds (best of 2, KR_PASSES=1), fold_gpu_check's exact results (3 fixtures and the
# edge grids), how many batches ran tiled, and whether the fold/best/tce lines are IDENTICAL (fold
# lines without their kernel-ms field, the others whole).
cmp_lines() { awk '/^fold/ { $NF = "" } /^(fold|best|tce)/ { print }' "$1"; }
tile_run() {   # $1 = KR_SCREEN_TILE value; sets tt (fold s), prints the check lines
  KR_SCREEN_TILE=$1 OMP_NUM_THREADS=4 ./build/fold_gpu_check > /tmp/tchk.txt 2>/tmp/tchk.err; tchk=$?
  tok=$(grep -c "bitwise (3 fixtures): 0 periods differ" /tmp/tchk.txt); eok=$(grep -c "edge grids.*bitwise: 0 periods differ" /tmp/tchk.txt)
  tt=999; for rep in 1 2; do KR_SCREEN_TILE=$1 ./build/kr_search tests/data/k7_stitch > /tmp/tile$1.txt 2>/tmp/tile$1.err; x=$(fold_s /tmp/tile$1.txt); tt=$(echo "if (${x:-999} < $tt) ${x:-999} else $tt" | bc); done
  cmp_lines /tmp/tile$1.txt > /tmp/tile$1.cmp
  echo "   KR_SCREEN_TILE=$1: fold $tt s, fold_gpu_check exit $tchk, 3 fixtures $([ "$tok" = 1 ] && echo exact || echo FAIL), edge grids $([ "$eok" = 1 ] && echo exact || echo FAIL); $(grep -o 'screen batches tiled.*' /tmp/tchk.txt | head -1)"
  grep -h "KR_SCREEN_TILE=.*batches tiled" /tmp/tile$1.err | tail -1 | sed 's/^/      kr_search: /'
  grep -h "mismatch" /tmp/tchk.err | head -3 | sed 's/^/      /'
}
echo "== period-tiled screen, Kepler-7, 14 durations, 1 pass (SMALL=$KR_SCREEN_SMALL)"
tile_run 0; t0=$tt; cp /tmp/tile0.cmp /tmp/untiled.cmp
for k in 4 8 16; do
  tile_run $k
  nd=$(diff /tmp/untiled.cmp /tmp/tile$k.cmp | grep -c '^<'); nl=$(wc -l < /tmp/untiled.cmp)
  echo "      fold/best/tce lines identical to the untiled screen: $(cmp -s /tmp/untiled.cmp /tmp/tile$k.cmp && [ "$nl" -gt 0 ] && echo YES || echo "NO ($nd of $nl differ)"); speed-up $(echo "scale=2; $t0 / $tt" | bc)x"
done
unset KR_SCREEN_TILE
# Two searches sharing the GPU (KR_GPU_SLOTS=2) vs one at a time: does the GPU have room for a second search?
export KR_GPU_LOCK_DIR=/tmp/gl; mkdir -p $KR_GPU_LOCK_DIR
t0=$(date +%s.%N); KR_GPU_SLOTS=1 ./build/kr_search tests/data/k7_stitch > /dev/null 2>&1 & KR_GPU_SLOTS=1 ./build/kr_search tests/data/k7_stitch > /dev/null 2>&1; wait; t1=$(date +%s.%N)
KR_GPU_SLOTS=2 ./build/kr_search tests/data/k7_stitch > /dev/null 2>&1 & KR_GPU_SLOTS=2 ./build/kr_search tests/data/k7_stitch > /dev/null 2>&1; wait; t2=$(date +%s.%N)
echo "== two searches: one GPU slot $(echo "$t1 - $t0" | bc) s wall, two slots $(echo "$t2 - $t1" | bc) s wall"
export KR_GPU_LOCK_DIR=none
# Hardware counters for the fold kernels (needs profiling permission on the host; skipped if refused)
NCU=$(command -v ncu || ls /usr/local/cuda/bin/ncu /opt/nvidia/nsight-compute/*/ncu 2>/dev/null | head -1)
if [ -z "$NCU" ]; then apt-get install -y -q --no-install-recommends cuda-nsight-compute-12-6 >/dev/null 2>&1; NCU=$(ls /usr/local/cuda/bin/ncu /opt/nvidia/nsight-compute/*/ncu 2>/dev/null | head -1); fi
if [ -n "$NCU" ]; then
  echo "== ncu ($NCU): screen and refine kernels, 1.5-h and 15-h durations"
  timeout 900 "$NCU" --target-processes all -k regex:'screen|refine' -c 12 --section SpeedOfLight --section MemoryWorkloadAnalysis --section Occupancy --section LaunchStats --section WarpStateStats \
     --csv --page raw --metrics gpu__time_duration.sum,dram__bytes_read.sum,lts__t_sector_hit_rate.pct,l1tex__t_sector_hit_rate.pct,sm__throughput.avg.pct_of_peak_sustained_elapsed,gpu__compute_memory_throughput.avg.pct_of_peak_sustained_elapsed,dram__throughput.avg.pct_of_peak_sustained_elapsed,lts__throughput.avg.pct_of_peak_sustained_elapsed,smsp__warp_issue_stalled_long_scoreboard_per_warp_active.pct,smsp__warp_issue_stalled_lg_throttle_per_warp_active.pct,smsp__inst_executed.sum,launch__grid_size,launch__block_size,sm__warps_active.avg.pct_of_peak_sustained_active \
     ./build/kr_search tests/data/k7_stitch > /tmp/ncu.csv 2>/tmp/ncu.err
  if grep -q ERR_NVGPUCTRPERM /tmp/ncu.err /tmp/ncu.csv 2>/dev/null; then echo "   profiling not permitted on this host"; else
    python3 - <<'PY'
import csv
rows=list(csv.reader(open('/tmp/ncu.csv')))
h=[i for i,r in enumerate(rows) if r and r[0]=='ID']
if not h: print(open('/tmp/ncu.err').read()[-1500:]); raise SystemExit
hdr=rows[h[0]]; data=[r for r in rows[h[0]+2:] if len(r)==len(hdr)]
want=['Kernel Name','gpu__time_duration.sum','launch__grid_size','launch__block_size','dram__bytes_read.sum','dram__throughput.avg.pct_of_peak_sustained_elapsed','lts__throughput.avg.pct_of_peak_sustained_elapsed','lts__t_sector_hit_rate.pct','l1tex__t_sector_hit_rate.pct','sm__throughput.avg.pct_of_peak_sustained_elapsed','sm__warps_active.avg.pct_of_peak_sustained_active','smsp__warp_issue_stalled_long_scoreboard_per_warp_active.pct','smsp__warp_issue_stalled_lg_throttle_per_warp_active.pct','smsp__inst_executed.sum']
idx=[hdr.index(w) for w in want if w in hdr]
short={'gpu__time_duration.sum':'ns','launch__grid_size':'grid','launch__block_size':'blk','dram__bytes_read.sum':'dramB','dram__throughput.avg.pct_of_peak_sustained_elapsed':'dram%','lts__throughput.avg.pct_of_peak_sustained_elapsed':'L2%','lts__t_sector_hit_rate.pct':'L2hit%','l1tex__t_sector_hit_rate.pct':'L1hit%','sm__throughput.avg.pct_of_peak_sustained_elapsed':'SM%','sm__warps_active.avg.pct_of_peak_sustained_active':'occ%','smsp__warp_issue_stalled_long_scoreboard_per_warp_active.pct':'stallMem%','smsp__warp_issue_stalled_lg_throttle_per_warp_active.pct':'stallLG%','smsp__inst_executed.sum':'inst'}
print('   '+' | '.join(short.get(hdr[i],'kernel') for i in idx))
for r in data: print('   '+' | '.join((r[i].split('(')[0][:28] if hdr[i]=='Kernel Name' else r[i]) for i in idx))
PY
  fi
else echo "== ncu not available"; fi
nvidia-smi --query-gpu=temperature.gpu,clocks.sm,power.draw --format=csv,noheader
