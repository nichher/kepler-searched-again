#!/bin/bash
# Compile the GPU fold kernels in NVIDIA's CUDA 12.6 container (no GPU needed) and save what the compiler
# made of them: registers, spills, shared memory and constant memory per kernel (ptxas -v and
# cuobjdump --dump-resource-usage), PTX, and SASS for sm_86 (RTX 3090/3080/A4000) and sm_89 (RTX 40xx).
set -u
docker run --rm -v "$PWD":/w -v "$OUT":/out -w /w nvidia/cuda:12.6.3-devel-ubuntu24.04 bash -c '
set -u
nvcc --version | tail -2
for a in 86 89; do
  for f in src/kfold_cuda_screen.cu src/kfold_cuda.cu; do
    b=$(basename $f .cu)
    nvcc -O3 -std=c++17 -arch=sm_$a -Xptxas -v -c $f -o /tmp/${b}_$a.o 2> /out/${b}_sm$a.ptxas.txt
    nvcc -O3 -std=c++17 -arch=sm_$a -ptx $f -o /out/${b}_sm$a.ptx
    cuobjdump --dump-resource-usage /tmp/${b}_$a.o > /out/${b}_sm$a.resources.txt
    cuobjdump -sass /tmp/${b}_$a.o > /out/${b}_sm$a.sass
    echo "== $b sm_$a: $(grep -c "Function properties" /out/${b}_sm$a.ptxas.txt) functions, SASS lines $(wc -l < /out/${b}_sm$a.sass)"
    grep -E "Compiling entry|registers|spill" /out/${b}_sm$a.ptxas.txt | sed "s/ptxas info    : //" | paste - - - | cut -c1-260
  done
done
for f in /out/*.sass; do gzip -9 $f; done
'
ls -la "$OUT"
