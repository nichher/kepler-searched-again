#!/bin/bash
# Set up a rented GPU machine for the K2 search (run from the repo root): packages, then the GPU search
# (build/kr_search) and, with K2_CPU_BUILD=1, the CPU-only one (build/kr_search_cpu). Exit 3 if CUDA fails.
export DEBIAN_FRONTEND=noninteractive
apt-get update -q >/dev/null && apt-get install -y -q --no-install-recommends build-essential libfftw3-dev bc curl \
  python3-numpy python3-astropy >/dev/null 2>&1 || { echo "apt failed"; exit 1; }
mkdir -p build
gcc -O3 -march=native -fopenmp -c src/kfold.c -o build/kfold.o && gcc -O3 -march=native -c src/whiten.c -o build/whiten.o || exit 1
nvcc -O3 -std=c++17 -arch=native -Xcompiler -fopenmp tools/kr_search.cu src/kfold_cuda.cu src/kfold_cuda_screen.cu build/kfold.o build/whiten.o \
  -o build/kr_search -lgomp -lfftw3 || { echo "kr_search build failed"; exit 1; }
nvcc -O2 -arch=native tools/cuda_smoke.cu -o build/cuda_smoke && ./build/cuda_smoke > /dev/null || { echo "CUDA does not work here"; exit 3; }
if [ "${K2_CPU_BUILD:-0}" = 1 ]; then
  g++ -O3 -march=native -fopenmp -DFOLD_CPU -x c++ tools/kr_search.cu -x none build/kfold.o build/whiten.o -o build/kr_search_cpu -lfftw3 -lm || exit 1
fi
echo "setup ok: $(nvidia-smi --query-gpu=name --format=csv,noheader | head -1), $(nproc) CPUs"
