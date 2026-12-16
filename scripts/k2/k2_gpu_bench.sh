#!/bin/bash
# K2 benchmark on a rented GPU machine (run from the repo root by scripts/vast_gpu_test.sh, TEST_SCRIPT).
# Downloads the light curves in tools/k2/bench_keys.txt from MAST's public S3 bucket, then times each
# stage on its own: download, K2 dump (tools/k2/k2_dump.py), the GPU search (tools/kr_search.cu) with
# different numbers of concurrent GPU searches, and the CPU-only search, so the full-run cost can be
# priced from the slowest stage. Prints results for the three test stars (K2-3, WASP-47, K2-138).
# env: K2B_N (stars to use, default all), K2B_SLOTS (GPU slot settings, default "1 2 4"), K2B_CPU_N (stars
# for the CPU-only timing, default 64), K2B_VARIANT (extra build tag printed in the header)
set -o pipefail
export DEBIAN_FRONTEND=noninteractive
T0=$(date +%s)
t() { echo "[$(( $(date +%s) - T0 ))s] $*"; }
if [ -z "${K2B_NOGPU:-}" ]; then apt-get update -q >/dev/null && apt-get install -y -q --no-install-recommends build-essential libfftw3-dev bc curl \
  python3-numpy python3-astropy >/dev/null 2>&1 || { echo "apt failed"; exit 1; }; fi
NCPU=$(nproc); Q=$(awk '{ if ($1 != "max") printf "%d", $1 / $2 }' /sys/fs/cgroup/cpu.max 2>/dev/null); [ -n "$Q" ] && [ "$Q" -gt 0 ] && [ "$Q" -lt "$NCPU" ] && NCPU=$Q
echo "== machine: $(nvidia-smi 2>/dev/null --query-gpu=name,memory.total --format=csv,noheader | head -1); $NCPU CPUs usable ($(nproc) visible); $(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2); variant ${K2B_VARIANT:-base}"
mkdir -p build
gcc -O3 -march=native -fopenmp -c src/kfold.c -o build/kfold.o && gcc -O3 -march=native -c src/whiten.c -o build/whiten.o || exit 1
[ -n "${K2B_NOGPU:-}" ] || nvcc -O3 -std=c++17 -arch=native -Xcompiler -fopenmp tools/kr_search.cu src/kfold_cuda.cu src/kfold_cuda_screen.cu build/kfold.o build/whiten.o -o build/kr_search -lgomp -lfftw3 || exit 1
g++ -O3 -march=native -fopenmp -DFOLD_CPU -x c++ tools/kr_search.cu -x none build/kfold.o build/whiten.o -o build/kr_search_cpu -lfftw3 -lm || exit 1
t "built"

W=${K2B_DIR:-/root/k2b}; mkdir -p $W/fits $W/dump $W/out
head -n "${K2B_N:-100000}" tools/k2/bench_keys.txt > $W/keys.txt
N=$(wc -l < $W/keys.txt)
s=$(date +%s.%N)
xargs -P 32 -I{} sh -c 'curl -sf --retry 3 -o '"$W"'/fits/$(basename {}) https://stpubdata.s3.amazonaws.com/{}' < $W/keys.txt
e=$(date +%s.%N); nf=$(ls $W/fits | wc -l); mb=$(du -sm $W/fits | cut -f1)
echo "== download: $nf/$N files, $mb MB in $(echo "$e - $s" | bc -l | xargs printf %.1f) s ($(echo "$mb / ($e - $s)" | bc -l | xargs printf %.1f) MB/s)"

dump1() { f=$1; b=$(basename "$f" _llc.fits); id=${b:4:9}; python3 tools/k2/k2_dump.py "$W/dump/$b" "$id" "$f" > "$W/dump/$b.log" 2>&1 || echo "dumpfail $b"; }
export -f dump1; export W
s=$(date +%s.%N)
ls $W/fits/*.fits | xargs -P "$NCPU" -I{} bash -c 'dump1 {}'
e=$(date +%s.%N); nd=$(ls -d $W/dump/*/ | wc -l)
echo "== dump: $nd dumps in $(echo "$e - $s" | bc -l | xargs printf %.1f) s with $NCPU parallel ($(echo "$nd * 3600 / ($e - $s)" | bc -l | xargs printf %.0f) stars/h)"
grep -h '^k2dump' $W/dump/*.log | awk '{split($11, a, ":"); c[a[1]]++} END {for (k in c) printf "  flux %s: %d\n", k, c[k]}'
grep -h '^k2dump' $W/dump/*.log | awk '{print $9}' | sort -n | awk '{a[NR]=$1} END {printf "  cdpp ppm: median %s, 10%% %s, 90%% %s\n", a[int(NR/2)+1], a[int(NR/10)+1], a[int(NR*0.9)+1]}'

search_all() {   # $1 = binary, $2 = parallel jobs, $3 = outdir, $4 = list
  ls -d $W/dump/*/ | head -n "${4:-1000000}" | xargs -P "$2" -I{} bash -c 'd={}; b=$(basename $d); '"$1"' $d > '"$3"'/$b.txt 2> '"$3"'/$b.err'
}
summ() {   # $1 = outdir, $2 = seconds
  local n=$(grep -l '^star .* ok' $1/*.txt 2>/dev/null | wc -l)
  echo "  $n stars ok in $(printf %.1f $2) s = $(echo "$n * 3600 / $2" | bc -l | xargs printf %.0f) stars/h; per star: $(grep -h '^star' $1/*.txt | awk '{w+=$5; f+=$7; g+=$NF; n++} END {printf "whiten %.2f s, fold %.2f s, gpu wait %.2f s", w/n, f/n, g/n}'); errors $(cat $1/*.err | grep -vc '^$')"
}
export OMP_NUM_THREADS=1
[ -n "${K2B_NOGPU:-}" ] && K2B_SLOTS=none
for slots in ${K2B_SLOTS:-1 2 4}; do [ "$slots" = none ] && break
  export KR_GPU_LOCK_DIR=/root/gpulock$slots KR_GPU_SLOTS=$slots; mkdir -p $KR_GPU_LOCK_DIR $W/out/gpu$slots
  s=$(date +%s.%N); search_all "$PWD/build/kr_search" "$NCPU" $W/out/gpu$slots; e=$(date +%s.%N)
  echo "== GPU search, $NCPU parallel, KR_GPU_SLOTS=$slots:"; summ $W/out/gpu$slots "$(echo "$e - $s" | bc -l)"
done
mkdir -p $W/out/cpu
s=$(date +%s.%N); KR_GPU_LOCK_DIR=none search_all "$PWD/build/kr_search_cpu" "$NCPU" $W/out/cpu "${K2B_CPU_N:-64}"; e=$(date +%s.%N)
echo "== CPU-only search, $NCPU parallel, ${K2B_CPU_N:-64} stars:"; summ $W/out/cpu "$(echo "$e - $s" | bc -l)"

g=$(ls -d $W/out/gpu* 2>/dev/null | head -1); g=${g:-$W/out/cpu}
echo "== GPU vs CPU agreement on the CPU stars (best line):"
n=0; d=0; for f in $W/out/cpu/*.txt; do b=$(basename $f); [ -f $g/$b ] || continue; n=$((n+1))
  a=$(grep '^best' $f | awk '{printf "%.1f %.4f", $4, $5}'); c=$(grep '^best' $g/$b | awk '{printf "%.1f %.4f", $4, $5}'); [ "$a" = "$c" ] || { d=$((d+1)); echo "  differs $b: cpu $a gpu $c"; }; done
echo "  $n compared, $d differ"
echo "== test stars (GPU):"
for b in ktwo201367065-c01 ktwo206103150-c03 ktwo245950175-c12 ktwo245950175-c19; do
  echo "  $b $(grep -h '^k2dump' $W/dump/$b.log | awk '{print $11, $9 " ppm"}')"
  grep '^tce' $g/$b.txt | awk '{printf "    pass %s P %.4f MES %.2f n %s mes_wo_max %.1f\n", $3, $6, $5, $8, $10}'
done
echo "== stars over threshold (best MES >= 7.1): $(grep -h '^best' $g/*.txt | awk '$4 >= 7.1' | wc -l) of $(ls $g/*.txt | wc -l)"
t "bench done"
