#!/bin/bash
# Runs on the GPU pod: A/B kernel timing (baseline vs candidate), then the candidate's edge cases.
cd /root/kepler
nvidia-smi --query-gpu=name --format=csv,noheader
(apt-get update -q && apt-get install -y -q --no-install-recommends build-essential) >/dev/null 2>&1
gcc -O3 -fopenmp -c src/kfold.c -o kfold.o && gcc -O2 tools/make_synth.c -o make_synth -lm
nvcc -O3 -std=c++17 -arch=native -Xcompiler -fopenmp -Xptxas -v tools/ab_gpu.cu src/kfold_cuda.cu tools/kfold_cuda_baseline.cu kfold.o -o ab_gpu -lgomp 2>&1 | grep -E "error|registers"
nvcc -O2 -std=c++17 -arch=native -Xcompiler -fopenmp tools/test_gpu_edges.cu src/kfold_cuda.cu kfold.o -o test_gpu_edges -lgomp 2>&1 | grep error
./make_synth syn >/dev/null
echo "=== A/B, all 14 durations"; ./ab_gpu syn 71427
echo "=== candidate edge cases"; ./test_gpu_edges
