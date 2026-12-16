#!/bin/bash
# K2 benchmark on a rented GPU machine (run from the repo root by scripts/vast_gpu_test.sh, TEST_SCRIPT).
# Downloads the light curves in tools/k2/bench_keys.txt from MAST's public S3 bucket, then times each
# stage on its own: download, K2 dump (tools/k2/k2_dump.py), the GPU search (tools/kr_search.cu) with
# different numbers of concurrent GPU searches, and the CPU-only search, so the full-run cost can be
# priced from the slowest stage. Prints results for the three test stars (K2-3, WASP-47, K2-138).
# env: K2B_N (stars to use, default all), K2B_SLOTS (one-star-per-process GPU slot settings, default "4";
# "none" skips), K2B_BATCH_P (numbers of concurrent kr_search --k2-batch processes, default "4 8 16"),
# K2B_BATCH_N (stars per batch process call, default 16), K2B_NOREUSE=1 (also time batch mode without
# device-buffer reuse), K2B_DL_TEST=1 (time four download routes on 100 files each first), K2B_CPU_N (stars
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
echo "== network: $(curl -s -m 10 https://ipinfo.io/json | tr -d '\n ' | grep -o '"\(city\|region\|country\|org\)":"[^"]*"' | tr '\n' ' ')"
dl() {   # $1 = key list, $2 = URL prefix, $3 = parallel; prints MB/s
  local s=$(date +%s.%N) b0=$(du -sb $W/fits | cut -f1)
  xargs -P "$3" -I{} sh -c 'f='"$W"'/fits/$(basename {}); [ -s $f ] || curl -sf --retry 3 --connect-timeout 20 -o $f '"$2"'{}' < "$1"
  local e=$(date +%s.%N) b1=$(du -sb $W/fits | cut -f1)
  echo "$(( (b1 - b0) / 1000000 )) MB in $(echo "$e - $s" | bc -l | xargs printf %.1f) s = $(echo "($b1 - $b0) / 1000000 / ($e - $s)" | bc -l | xargs printf %.2f) MB/s"
}
if [ -n "${K2B_DL_TEST:-}" ]; then   # the same kind of files through four routes, 100 each (keys 5..404)
  sed -n 5,104p $W/keys.txt > $W/k_a; sed -n 105,204p $W/keys.txt > $W/k_b; sed -n 205,304p $W/keys.txt > $W/k_c; sed -n 305,404p $W/keys.txt > $W/k_d
  sed 's#^k2/public/lightcurves/#missions/k2/lightcurves/#' $W/k_c > $W/k_c2
  echo "== download test, 100 files each:"
  echo "  S3 stpubdata, 32 parallel: $(dl $W/k_a https://stpubdata.s3.amazonaws.com/ 32)"
  echo "  S3 stpubdata, 128 parallel: $(dl $W/k_b https://stpubdata.s3.amazonaws.com/ 128)"
  echo "  MAST archive.stsci.edu, 32 parallel: $(dl $W/k_c2 https://archive.stsci.edu/ 32)"
  echo "  S3 regional us-east-1 endpoint, 32 parallel: $(dl $W/k_d https://s3.us-east-1.amazonaws.com/stpubdata/ 32)"
fi
s=$(date +%s.%N)
echo "== download (rest, S3, 64 parallel): $(dl $W/keys.txt https://stpubdata.s3.amazonaws.com/ 64)"
e=$(date +%s.%N); nf=$(ls $W/fits | wc -l)
echo "== download: $nf/$N files present"

# one persistent dump process per CPU (k2_dump.py --batch), each with its share of the files
ls $W/fits/*.fits | awk -v W=$W '{b=$0; sub(/.*\//, "", b); sub(/_llc.fits$/, "", b); print W "/dump/" b, substr(b, 5, 9), $0}' > $W/dumpjobs.txt
rm -f $W/dumpjobs.part.*; split -n r/$NCPU $W/dumpjobs.txt $W/dumpjobs.part.
s=$(date +%s.%N)
for f in $W/dumpjobs.part.*; do python3 tools/k2/k2_dump.py --batch < $f > $f.log 2>&1 & done; wait
e=$(date +%s.%N); nd=$(ls -d $W/dump/*/ | wc -l)
for f in $W/dumpjobs.part.*.log; do awk -v W=$W '$1=="k2dump"{b="ktwo" $2 "-c" sprintf("%02d", $3 % 100); print > (W "/dump/" b ".log")}' $f; done
echo "== dump: $nd dumps in $(echo "$e - $s" | bc -l | xargs printf %.1f) s with $NCPU parallel ($(echo "$nd * 3600 / ($e - $s)" | bc -l | xargs printf %.0f) stars/h)"
grep -h '^k2dump' $W/dump/*.log | awk '{split($11, a, ":"); c[a[1]]++} END {for (k in c) printf "  flux %s: %d\n", k, c[k]}'
grep -h '^k2dump' $W/dump/*.log | awk '{print $9}' | sort -n | awk '{a[NR]=$1} END {printf "  cdpp ppm: median %s, 10%% %s, 90%% %s\n", a[int(NR/2)+1], a[int(NR/10)+1], a[int(NR*0.9)+1]}'

search_all() {   # $1 = binary, $2 = parallel jobs, $3 = outdir, $4 = list
  ls -d $W/dump/*/ | head -n "${4:-1000000}" | xargs -P "$2" -I{} bash -c 'd={}; b=$(basename $d); '"$1"' $d > '"$3"'/$b.txt 2> '"$3"'/$b.err'
}
summ() {   # $1 = outdir, $2 = seconds
  local n=$(cat $1/*.txt 2>/dev/null | grep -c '^star .* ok ')
  echo "  $n stars ok in $(printf %.1f $2) s = $(echo "$n * 3600 / $2" | bc -l | xargs printf %.0f) stars/h; per star: $(grep -h '^star' $1/*.txt | awk '{w+=$5; f+=$7; g+=$NF; n++} END {printf "whiten %.2f s, fold %.2f s, gpu wait %.2f s", w/n, f/n, g/n}'); errors $(cat $1/*.err | grep -vc '^$')"
}
export OMP_NUM_THREADS=1
[ -n "${K2B_NOGPU:-}" ] && K2B_SLOTS=none
for slots in ${K2B_SLOTS:-4}; do [ "$slots" = none ] && break
  export KR_GPU_LOCK_DIR=/root/gpulock$slots KR_GPU_SLOTS=$slots; mkdir -p $KR_GPU_LOCK_DIR $W/out/gpu$slots
  s=$(date +%s.%N); search_all "$PWD/build/kr_search" "$NCPU" $W/out/gpu$slots; e=$(date +%s.%N)
  echo "== GPU search, $NCPU parallel, KR_GPU_SLOTS=$slots:"; summ $W/out/gpu$slots "$(echo "$e - $s" | bc -l)"
done
gpuutil() { command -v nvidia-smi >/dev/null || { : > $1; echo 0; return; }; nvidia-smi --query-gpu=utilization.gpu --format=csv,noheader,nounits -lms 500 > $1 2>/dev/null & echo $!; }
batch_run() {   # $1 = parallel processes, $2 = outdir, then env for kr_search
  local P=$1 o=$2; shift 2; mkdir -p $o
  ls -d $W/dump/*/ | sed 's#/$##' | split -l "${K2B_BATCH_N:-16}" - $o/list.
  local u=$(gpuutil $o/util.txt) s=$(date +%s.%N)
  ls $o/list.* | xargs -P "$P" -I{} bash -c 'env '"$*"' '"$PWD/build/${KBIN:-kr_search}"' --k2-batch 7.1 $(cat {}) > {}.txt 2> {}.err'
  local e=$(date +%s.%N); kill $u 2>/dev/null
  for f in $o/list.*.txt; do mv $f $o/$(basename $f .txt | sed 's/^list\.//').txt; done
  for f in $o/list.*.err; do mv $f $o/$(basename $f .err | sed 's/^list\.//').err; done
  echo "== GPU search, batch mode, $P processes x ${K2B_BATCH_N:-16} stars per call ${*:-}:"; summ $o "$(echo "$e - $s" | bc -l)"
  echo "  GPU utilization: mean $(awk '{s+=$1; n++} END {printf "%.0f", n ? s/n : 0}' $o/util.txt)%, peak memory $(nvidia-smi --query-gpu=memory.used --format=csv,noheader 2>/dev/null | head -1)"
}
[ -n "${K2B_NOGPU:-}" ] && KBIN=kr_search_cpu
for P in ${K2B_BATCH_P:-4 8 16}; do batch_run $P $W/out/batch$P KR_GPU_LOCK_DIR=none OMP_NUM_THREADS=1 CUDA_VISIBLE_DEVICES=0; done
[ -n "${K2B_NOREUSE:-}" ] && batch_run 8 $W/out/batchnr KR_K2_REUSE=0 OMP_NUM_THREADS=1 CUDA_VISIBLE_DEVICES=0
# the search results must not depend on the mode: all tce and best lines, every star
ref=$(ls -d $W/out/gpu* 2>/dev/null | head -1)
for o in $W/out/batch*; do [ -n "$ref" ] || break
  a=$(cat $ref/*.txt | grep -E '^(tce|best) ' | sort | md5sum); b=$(cat $o/*.txt | grep -E '^(tce|best) ' | sort | md5sum)
  echo "== $(basename $o) vs $(basename $ref): tce+best lines $( [ "$a" = "$b" ] && echo identical || echo "DIFFER ($(diff <(cat $ref/*.txt | grep -E '^(tce|best) ' | sort) <(cat $o/*.txt | grep -E '^(tce|best) ' | sort) | grep -c '^[<>]') lines)")"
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
