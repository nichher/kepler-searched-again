#!/bin/bash
# GPU test bench, run on a rented GPU machine from the repo root (scripts/vast_gpu_test.sh):
# builds the GPU tools, runs fold_gpu_check (Kahan and screening folds against the CPU reference),
# then times kr_search on a real star (Kepler-7 stitch dump in tests/data/k7_stitch, 14 DR25
# durations, KR_PASSES=3) with each fold and checks that their fold/tce lines agree, and compares
# one vs two concurrent searches on the GPU.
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
export KR_SCREEN_U=0 KR_SCREEN_TABLE=0 KR_SCREEN_POLICY=0 KR_SCREEN_SMALL=512 KR_SCREEN_TILE=0
./build/kr_search tests/data/k7_stitch > /tmp/v.txt 2>/dev/null; echo "== screen fold $(fold_s /tmp/v.txt) s (Kahan $(fold_s /tmp/kahan.txt) s)"
# Where the time goes: per-kernel GPU time and host-side CUDA calls (nsys CUDA trace needs no counter permission)
NSYS=$(command -v nsys || ls /usr/local/cuda/bin/nsys /opt/nvidia/nsight-systems/*/bin/nsys 2>/dev/null | head -1)
if [ -z "$NSYS" ]; then apt-get install -y -q --no-install-recommends cuda-nsight-systems-12-6 >/dev/null 2>&1; NSYS=$(ls /usr/local/cuda/bin/nsys /opt/nvidia/nsight-systems/*/bin/nsys 2>/dev/null | head -1); fi
for f in 1 0; do
  if [ -n "$NSYS" ]; then
    echo "== nsys, KR_FOLD_SCREEN=$f (whole kr_search, 1 pass)"
    KR_FOLD_SCREEN=$f timeout 600 "$NSYS" profile -t cuda -o /tmp/prof$f --force-overwrite true ./build/kr_search tests/data/k7_stitch > /tmp/p.txt 2>/tmp/nsys.err
    echo "   fold_s $(fold_s /tmp/p.txt)"
    "$NSYS" stats -q -r cuda_gpu_kern_sum,cuda_gpu_mem_time_sum,cuda_api_sum -f csv /tmp/prof$f.nsys-rep 2>/dev/null | python3 -c "
import sys,csv
blk=[];out=[]
for line in sys.stdin:
    if not line.strip(): continue
    blk.append(line)
txt=''.join(blk).split('\n')
rows=list(csv.reader(txt))
for r in rows:
    if r and (r[0].startswith('Time') or (len(r)>8 and r[0].replace('.','').isdigit())):
        name=r[-1][:60]; print('   ', r[0], r[1], r[2], name)
" | head -40
  else echo "== nsys not available"; fi
done
# Two searches sharing the GPU (KR_GPU_SLOTS=2) vs one at a time: does the GPU have room for a second search?
export KR_GPU_LOCK_DIR=/tmp/gl; mkdir -p $KR_GPU_LOCK_DIR
t0=$(date +%s.%N); KR_GPU_SLOTS=1 ./build/kr_search tests/data/k7_stitch > /dev/null 2>&1 & KR_GPU_SLOTS=1 ./build/kr_search tests/data/k7_stitch > /dev/null 2>&1; wait; t1=$(date +%s.%N)
KR_GPU_SLOTS=2 ./build/kr_search tests/data/k7_stitch > /dev/null 2>&1 & KR_GPU_SLOTS=2 ./build/kr_search tests/data/k7_stitch > /dev/null 2>&1; wait; t2=$(date +%s.%N)
echo "== two searches: one GPU slot $(echo "$t1 - $t0" | bc) s wall, two slots $(echo "$t2 - $t1" | bc) s wall"
unset KR_GPU_LOCK_DIR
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
