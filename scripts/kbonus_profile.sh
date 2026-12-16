#!/bin/bash
# GPU profile of the search on one KBonus source (run on a pod by scripts/pilot_pod_run.sh when KB_PROFILE=1,
# after the build and unit gates). Prints to the run log (copied back): per-kernel Nsight Compute metrics if
# the host allows GPU performance counters, otherwise an Nsight Systems CUDA kernel summary. For feeding real
# numbers to a CUDA-tuning review (docs/background_stars.md, "Making it fast").
# Usage: kbonus_profile.sh PID   (env as for scripts/kbonus_star.sh)
set -u
P=$1; OUT=/root/prof; mkdir -p $OUT/stars $OUT/fail
export WORK_ROOT=/root/profwork KR_GPU_LOCK_DIR=none KB_CACHE=none
echo "=== profile: source $P"
KEEP_WORK=1 bash scripts/kbonus_star.sh "$P" $OUT >/dev/null 2>&1
head -1 $OUT/stars/$P.txt | cut -c1-300
D=$(ls -d /root/profwork/$P/dump 2>/dev/null || true)
if [ -z "$D" ]; then   # the star script removes its work dir: redo the front end by hand
  W=/root/profwork/p$P; mkdir -p $W
  ( export KIC=$P FORCE=1 OUT=/root/prof2 KR_DOWNLOAD_HOOK=$PWD/scripts/kbonus_download.sh; source scripts/star_common.sh; W=/root/profwork/p$P; mkdir -p $W/fits; download
    python3 tools/export_tps.py $W/fits $W/table.txt 1105 72531 $P > /dev/null
    octave-cli -q --eval "addpath('$PWD/tests/octave/pilot'); stitch_dump('$W/table.txt', $P, '$W/dump');" > /dev/null 2>&1 ) || true
  D=$W/dump
fi
[ -f $D/meta.txt ] || { echo "profile: no stitched dump"; exit 0; }
nvidia-smi --query-gpu=name,clocks.max.sm,memory.total --format=csv,noheader
CUDA=/usr/local/cuda; NCU=$(ls $CUDA/bin/ncu $CUDA/nsight-compute*/ncu 2>/dev/null | head -1); NSYS=$(ls $CUDA/bin/nsys /opt/nvidia/nsight-systems/*/bin/nsys 2>/dev/null | head -1)
[ -n "$NCU" ] || { apt-get install -y -q cuda-nsight-compute-12-6 >/dev/null 2>&1; NCU=$(ls $CUDA/bin/ncu /opt/nvidia/nsight-compute/*/ncu 2>/dev/null | head -1); }
[ -n "$NSYS" ] || { apt-get install -y -q cuda-nsight-systems-12-6 >/dev/null 2>&1; NSYS=$(ls $CUDA/bin/nsys /opt/nvidia/nsight-systems/*/bin/nsys 2>/dev/null | head -1); }
echo "ncu: ${NCU:-none}  nsys: ${NSYS:-none}"
export KR_PASSES=1
/usr/bin/time -f "wall %e s" ./build/kr_search $D > /dev/null 2> $OUT/plain.err; tail -1 $OUT/plain.err
if [ -n "$NCU" ] && timeout 1200 $NCU --target-processes all -k regex:'screen_kernel|refine_dense_kernel|refine_sparse_kernel' --launch-count 9 \
     --section SpeedOfLight --section Occupancy --section LaunchStats --section MemoryWorkloadAnalysis --section ComputeWorkloadAnalysis --section WarpStateStats \
     ./build/kr_search $D > $OUT/ncu.txt 2>&1 && ! grep -q ERR_NVGPUCTRPERM $OUT/ncu.txt; then
  echo "=== ncu (first 9 screen/refine kernel launches)"; grep -v "^==PROF==\|^fold\|^best\|^star\|^tce\|^peak" $OUT/ncu.txt | head -400
else
  echo "ncu unavailable or no counter access: $(grep -m1 -o 'ERR_NVGPUCTRPERM\|error.*' $OUT/ncu.txt 2>/dev/null | head -c 200)"
  if [ -n "$NSYS" ]; then
    timeout 900 $NSYS profile -t cuda -o $OUT/rep --force-overwrite true ./build/kr_search $D > /dev/null 2>&1
    echo "=== nsys cuda_gpu_kern_sum"; $NSYS stats -r cuda_gpu_kern_sum,cuda_api_sum,cuda_gpu_mem_time_sum $OUT/rep.nsys-rep 2>/dev/null | head -80
  fi
fi
echo "=== profile end"
