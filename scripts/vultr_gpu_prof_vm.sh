#!/bin/bash
# VM side of scripts/vultr_gpu_prof.sh: on a fresh Vultr GPU VM (Ubuntu 24.04, root, our own NVIDIA driver), build
# tools/kr_search.cu and profile the fold kernels with Nsight Compute, which Vast containers refuse
# (ERR_NVGPUCTRPERM: the host driver restricts counters). Inputs: /root/kr/src.tgz (git archive + stitch dumps in
# prof_dumps/<pid>/). Output: /root/prof (logs, ncu report, CSV pages). Markers: /root/kr_phase.
# Usage: vultr_gpu_prof_vm.sh DEADLINE_EPOCH
set -uo pipefail
DEADLINE=${1:?deadline}
P=/root/prof; mkdir -p "$P"
phase() { echo "$*" > /root/kr_phase; echo "== $(date -u +%T) $*"; }
left() { echo $(( DEADLINE - $(date +%s) )); }
trap 'rc=$?; [ -f /root/kr_done ] || { echo "done exit-$rc" > /root/kr_phase; touch /root/kr_done; }' EXIT
export DEBIAN_FRONTEND=noninteractive
phase setup
cd /root/kr && tar xzf src.tgz || { phase "done untar-failed"; exit 1; }
for a in 1 2 3 4; do apt-get update -q > /root/apt.log 2>&1 && break; sleep $((15 * a)); done
apt-get install -y -q --no-install-recommends build-essential libfftw3-dev pciutils wget ca-certificates >> /root/apt.log 2>&1 \
  || { phase "done apt-failed"; exit 1; }
lspci | grep -i nvidia | tee "$P/lspci.txt"
if ! nvidia-smi > /dev/null 2>&1; then
  phase driver
  apt-get install -y -q nvidia-driver-570-server nvidia-utils-570-server >> /root/apt.log 2>&1 \
    || apt-get install -y -q nvidia-driver-550-server nvidia-utils-550-server >> /root/apt.log 2>&1 \
    || { phase "done driver-install-failed"; exit 1; }
  modprobe nvidia 2>> /root/apt.log || true
  nvidia-smi > /dev/null 2>&1 || { phase "done driver-not-loaded"; tail -20 /root/apt.log; exit 1; }
fi
nvidia-smi | tee "$P/nvidia-smi.txt"
nvidia-smi -q | grep -iE 'virtualization|vgpu|host vgpu|product name|driver version' | tee -a "$P/nvidia-smi.txt"
phase cuda
if ! command -v nvcc > /dev/null && [ ! -x /usr/local/cuda/bin/nvcc ]; then
  wget -q https://developer.download.nvidia.com/compute/cuda/repos/ubuntu2404/x86_64/cuda-keyring_1.1-1_all.deb -O /root/ck.deb \
    && dpkg -i /root/ck.deb >> /root/apt.log 2>&1 && apt-get update -q >> /root/apt.log 2>&1 \
    && apt-get install -y -q --no-install-recommends cuda-nvcc-12-6 cuda-cudart-dev-12-6 cuda-nsight-compute-12-6 cuda-nsight-systems-12-6 >> /root/apt.log 2>&1 \
    || { phase "done cuda-install-failed"; tail -20 /root/apt.log; exit 1; }
fi
export PATH=/usr/local/cuda/bin:/usr/local/cuda-12.6/bin:$PATH
NCU=$(command -v ncu || ls /opt/nvidia/nsight-compute/*/ncu /usr/local/cuda*/bin/ncu 2>/dev/null | head -1)
echo "nvcc: $(nvcc --version | tail -1); ncu: ${NCU:-missing}" | tee "$P/tools.txt"
phase build
mkdir -p build
gcc -O3 -march=native -fopenmp -c src/kfold.c -o build/kfold.o > "$P/build.log" 2>&1 \
  && gcc -O3 -march=native -ffp-contract=off -c src/whiten.c -o build/whiten.o >> "$P/build.log" 2>&1 \
  && nvcc -O3 -std=c++17 -arch=native -lineinfo -Xcompiler -fopenmp tools/kr_search.cu src/kfold_cuda.cu src/kfold_cuda_screen.cu \
       build/kfold.o build/whiten.o -o build/kr_search -lgomp -lfftw3 >> "$P/build.log" 2>&1 \
  || { phase "done build-failed"; tail -30 "$P/build.log"; exit 1; }
nvcc -O2 -arch=native tools/cuda_smoke.cu -o build/cuda_smoke >> "$P/build.log" 2>&1 && ./build/cuda_smoke | tee "$P/cuda_smoke.txt"
export KR_GPU_LOCK_DIR=none KR_MAX_PERIOD=30 KR_PASSES=3 OMP_NUM_THREADS=1   # KBonus search settings, one process
phase timing
for d in prof_dumps/*/; do
  pid=$(basename "$d")
  /usr/bin/time -f "%e s wall, %M kB" -o "$P/time_$pid.txt" ./build/kr_search "$d" > "$P/fold_$pid.txt" 2> "$P/fold_$pid.err"
  echo "$pid: $(cat "$P/time_$pid.txt"); $(grep '^star ' "$P/fold_$pid.txt" | cut -c1-200)"
done | tee "$P/timing.txt"
phase counters
"$NCU" --target-processes all -k regex:cuda_smoke --launch-count 1 --metrics sm__cycles_elapsed.avg ./build/cuda_smoke > "$P/ncu_probe.txt" 2>&1
"$NCU" --target-processes all --launch-count 1 --metrics sm__cycles_elapsed.avg ./build/cuda_smoke >> "$P/ncu_probe.txt" 2>&1
if grep -q 'ERR_NVGPUCTRPERM\|ERR_NVGPU\|not supported\|No kernels were profiled' "$P/ncu_probe.txt" && ! grep -q 'sm__cycles_elapsed' "$P/ncu_probe.txt"; then
  phase "done no-counters"; cat "$P/ncu_probe.txt"; touch /root/kr_done; exit 0
fi
phase ncu
pid=$(ls prof_dumps | head -1)
[ "$(left)" -gt 900 ] || { phase "done no-time-for-ncu"; touch /root/kr_done; exit 0; }
timeout $(( $(left) - 300 )) "$NCU" --target-processes all --import-source yes --set full \
  -k regex:'screen_kernel|refine_dense_kernel|refine_sparse_kernel' --launch-skip 0 --launch-count 18 \
  -o "$P/fold_$pid" ./build/kr_search "prof_dumps/$pid/" > "$P/ncu_run.log" 2>&1
echo "ncu exit $?"; tail -5 "$P/ncu_run.log"
if [ -f "$P/fold_$pid.ncu-rep" ]; then
  "$NCU" --import "$P/fold_$pid.ncu-rep" --page details --csv > "$P/ncu_details.csv" 2> /dev/null
  "$NCU" --import "$P/fold_$pid.ncu-rep" --page details > "$P/ncu_details.txt" 2> /dev/null
  "$NCU" --import "$P/fold_$pid.ncu-rep" --print-summary per-kernel > "$P/ncu_summary.txt" 2> /dev/null
  "$NCU" --import "$P/fold_$pid.ncu-rep" --page source --csv --print-source sass,cuda > "$P/ncu_source.csv" 2> /dev/null || true
  phase "done ok"
else
  phase "done ncu-no-report"
fi
touch /root/kr_done
