#!/bin/bash
# Runs on a rented pod: NASA's full TPS (Octave) on several Kepler stars in parallel, one per core.
# Started by .github/workflows/runpod-vet.yml; results collected by the same workflow's collect mode.
# Usage: vet_pod_run.sh "KIC1 KIC2 ..."
cd /root/kepler
export DEBIAN_FRONTEND=noninteractive
echo "start $(date -u)"; nproc
apt-get update -q >/dev/null && apt-get install -y -q --no-install-recommends build-essential git curl ca-certificates \
  octave octave-dev octave-statistics octave-signal python3-astropy python3-numpy >/dev/null 2>&1
octave-cli --version | head -1
scripts/get_nasa_code.sh >/dev/null   # includes PDC/DV helpers
make mex >/dev/null 2>&1; ls build/mex
# apply the fill_outliers fix once, before the parallel runs (each run re-checks it)
FO="third_party/kepler-pipeline/source-code/matlab/common/mfiles/wavelet/@waveletClass/private/fill_outliers.m"
grep -q 'noiseEstimationByQuarterEnabled, fittedTrend)' "$FO" || sed -i '0,/    noiseEstimationByQuarterEnabled)/s//    noiseEstimationByQuarterEnabled, fittedTrend)/' "$FO"
# All stars at once, one thread each: the pod's CPU quota is far below what nproc reports (a secure
# A5000 pod showed 96 CPUs but a 7.65-CPU cgroup quota), and nproc itself honours OMP_NUM_THREADS,
# so it cannot size the pool. Identical O(n log n) median_filter (src/mex/median_filter_fast.c).
NJOBS=$(echo "$1" | wc -w)
export KR_FAST_MEX=1 OMP_NUM_THREADS=1
echo "$1" | tr ' ' '\n' | grep . | xargs -P "$NJOBS" -I{} sh -c 'mkdir -p build/gate3b/{} && scripts/gate3b_nasa_tps.sh {} > build/gate3b/{}/log.txt 2>&1; echo "{} exit $?" >> build/gate3b/status.txt'
echo "end $(date -u)"; touch /root/done
