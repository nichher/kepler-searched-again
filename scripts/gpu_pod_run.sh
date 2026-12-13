#!/bin/bash
# Runs on the rented GPU pod (started by .github/workflows/runpod-bench.yml). Output -> /root/run.log.
set -x
cd /root/kepler
nvidia-smi --query-gpu=name,memory.total,clocks.max.sm --format=csv; nproc
(apt-get update -q && apt-get install -y -q --no-install-recommends build-essential) >/dev/null 2>&1
gcc -O3 -march=native -fopenmp -c src/kfold.c -o kfold.o
gcc -O2 tools/make_synth.c -o make_synth -lm
nvcc -O3 -std=c++17 -arch=native -Xcompiler -fopenmp -Xptxas -v tools/bench_gpu.cu src/kfold_cuda.cu kfold.o -o bench_gpu -lgomp 2>&1 | grep -E "error|registers"
nvcc -O2 -std=c++17 -arch=native -Xcompiler -fopenmp tools/test_gpu_edges.cu src/kfold_cuda.cu kfold.o -o test_gpu_edges -lgomp 2>&1 | grep -E "error"
echo "=== GPU EDGE CASES"
./test_gpu_edges
./make_synth syn
echo "=== EQUIVALENCE (CPU vs GPU), synthetic star"
./bench_gpu syn 71427 ${BENCH_DURS:-1.5 5.0 15.0}
if [ "${BENCH_TIMING:-1}" = 1 ]; then
  echo "=== GPU TIMING, synthetic star, all 14 DR25 durations"
  GPU_ONLY=1 ./bench_gpu syn 71427
fi
touch /root/done
