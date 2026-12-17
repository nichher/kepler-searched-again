#!/bin/bash
# Hardware-counter profile of the screening fold on a rented GPU (.github/workflows/runpod-prof.yml).
# 1. Is ncu allowed here (performance counters)? If not, say so and stop.
# 2. If yes: Nsight Compute details for screen_kernel launches on Kepler-7 (1 pass, 14 durations):
#    speed of light, memory workload (L1/L2/DRAM), compute workload, warp stall reasons, instruction mix,
#    occupancy, source counters (hot instructions).
cd /root/kepler || exit 1
trap 'touch /root/done' EXIT
export DEBIAN_FRONTEND=noninteractive
apt-get update -q >/dev/null && apt-get install -y -q --no-install-recommends build-essential libfftw3-dev >/dev/null 2>&1
nvidia-smi --query-gpu=name,driver_version,clocks.max.sm --format=csv,noheader
mkdir -p build
gcc -O3 -march=native -fopenmp -c src/kfold.c -o build/kfold.o && gcc -O3 -march=native -c src/whiten.c -o build/whiten.o || exit 1
nvcc -O3 -std=c++17 -arch=native -lineinfo -Xcompiler -fopenmp tools/kr_search.cu src/kfold_cuda.cu src/kfold_cuda_screen.cu build/kfold.o build/whiten.o -o build/kr_search -lgomp -lfftw3 || exit 1
NCU=$(command -v ncu || ls /usr/local/cuda/bin/ncu /opt/nvidia/nsight-compute/*/ncu 2>/dev/null | head -1)
[ -n "$NCU" ] || { apt-get install -y -q --no-install-recommends cuda-nsight-compute-12-6 >/dev/null 2>&1; NCU=$(ls /usr/local/cuda/bin/ncu /opt/nvidia/nsight-compute/*/ncu 2>/dev/null | head -1); }
[ -n "$NCU" ] || { echo "PROFILER: ncu not available"; exit 0; }
export KR_PASSES=1 OMP_NUM_THREADS=1
"$NCU" -k regex:screen -c 1 --metrics gpu__time_duration.sum ./build/kr_search tests/data/k7_stitch > /tmp/perm.txt 2>&1
if grep -q ERR_NVGPUCTRPERM /tmp/perm.txt; then echo "PROFILER: NOT PERMITTED (ERR_NVGPUCTRPERM)"; exit 0; fi
echo "PROFILER: PERMITTED"; grep -E "gpu__time_duration|==PROF==|Error" /tmp/perm.txt | head -5
# screen_kernel launches: the first durations (short, many periods) and a long one
timeout 2400 "$NCU" -k regex:screen_kernel --launch-skip 0 --launch-count 4 \
  --section SpeedOfLight --section MemoryWorkloadAnalysis --section MemoryWorkloadAnalysis_Tables \
  --section ComputeWorkloadAnalysis --section WarpStateStats --section InstructionStats --section Occupancy \
  --section LaunchStats --section SchedulerStats --section SourceCounters \
  --print-details all ./build/kr_search tests/data/k7_stitch > /tmp/ncu.txt 2>&1
echo "ncu exit $?"
grep -v "^\s*$" /tmp/ncu.txt | grep -v "^==PROF== \(Connected\|Profiling\|Disconnected\)" | head -700
timeout 900 "$NCU" -k regex:refine --launch-count 2 --section SpeedOfLight --section WarpStateStats ./build/kr_search tests/data/k7_stitch 2>&1 | grep -v "^\s*$" | tail -60
