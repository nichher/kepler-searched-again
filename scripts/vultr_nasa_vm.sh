#!/bin/bash
# Runs ON the rented Vultr VM as root (copied there by scripts/vultr_nasa.sh start, started detached).
# NASA path, CPU only, the same as .github/workflows/oracle.yml: Octave 8.4 + statistics, NASA's code,
# `make mex-cpu`, then scripts/nasa_star.sh per star with xargs -P. Settings from vultr.conf of the commit.
# Usage: vultr_nasa_vm.sh REPO_URL BRANCH SHA DEADLINE_EPOCH
# Progress for the poller: /root/kr_phase (setup | clone | build | search N | done REASON),
# results in /root/out/<STAGE>/stars/*.txt, run facts in /root/out/<STAGE>/vultr_run.txt.
# No credentials of any kind are used or needed here (public repo over https, public light curves).
set -uo pipefail
REPO=$1 BRANCH=$2 SHA=$3 DEADLINE=$4
phase() { echo "$1" > /root/kr_phase.tmp && mv -f /root/kr_phase.tmp /root/kr_phase; echo "== $(date -u +%FT%TZ) $1"; }
end() { phase "done $1"; exit 0; }
phase setup
export DEBIAN_FRONTEND=noninteractive
timeout 600 cloud-init status --wait > /dev/null 2>&1 || true
A=(apt-get -q -o DPkg::Lock::Timeout=900)
timeout 1500 "${A[@]}" update > /root/apt.log 2>&1 || end apt-update-failed
OCTDEV=octave-dev; apt-cache show octave-dev > /dev/null 2>&1 || OCTDEV=liboctave-dev
timeout 1800 "${A[@]}" install -y --no-install-recommends git curl jq bc time ca-certificates util-linux \
  build-essential octave $OCTDEV octave-statistics octave-signal python3 python3-numpy python3-astropy \
  python3-scipy >> /root/apt.log 2>&1 || { tail -20 /root/apt.log; end apt-install-failed; }
OCTV=$(octave-cli --version | head -1); echo "$OCTV"
# Octave 8.4 (Ubuntu 24.04) is the tested one; Octave 11 is known broken: stop before spending hours
echo "$OCTV" | grep -q 'version 8\.' || end octave-not-8
octave-cli -q --eval 'pkg load statistics; disp("statistics ok")' || end statistics-package-missing
phase clone
git clone -q --depth 1 -b "$BRANCH" "$REPO" /root/kr || end clone-failed
cd /root/kr || end clone-failed
if [ "$(git rev-parse HEAD)" != "$SHA" ]; then   # the branch moved on since this run was pushed
  git fetch -q --depth 1 origin "$SHA" && git checkout -q --detach FETCH_HEAD || end checkout-failed
fi
[ "$(git rev-parse HEAD)" = "$SHA" ] || end wrong-commit
echo "commit $(git rev-parse HEAD)"
phase build
scripts/get_nasa_code.sh || end nasa-code-failed
make mex-cpu > /root/build.log 2>&1 || { tail -30 /root/build.log; end build-failed; }
for f in mex/fold_phases mex/find_ses_in_mes mex/fold_periods mex/median_filter mex/moving_max mex_gpu/compute_periods_mex; do
  [ -f "build/$f.mex" ] || { echo "missing build/$f.mex"; tail -30 /root/build.log; end build-incomplete; }
done
# NASA's @waveletClass private helpers for the fast shims, made once before 30 stars start at the same time
ln -sfn "$PWD/third_party/kepler-pipeline/source-code/matlab/common/mfiles/wavelet/@waveletClass/private" \
  tests/octave/fast_shims/@waveletClass/private
source vultr.conf
export LC_ALL=C KR_FAST_TPS=${KR_FAST_TPS:-1} KR_MEX_LOG=1 OCT_TIMEOUT=${OCT_TIMEOUT:-9000} KR_INVERT=${KR_INVERT:-0}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1   # one thread per star (as the pod runs); stars run side by side
export WORK_ROOT=/root/work OUT=/root/out/$STAGE
rm -rf "$WORK_ROOT" "$OUT"; mkdir -p "$WORK_ROOT" "$OUT"
# 3 GB per star plus 4 GB spare, two vCPUs left for the system and sshd (the poller must get in)
memjobs=$(awk '/MemAvailable/ { print int(($2 / 1024 - 4000) / 3000) }' /proc/meminfo)
n=${NJOBS:-$(( $(nproc) - 2 ))}; [ "$n" -gt "$memjobs" ] && n=$memjobs; [ "$n" -lt 1 ] && n=1
# the search stops at RUN_MIN minutes, or earlier if setup was slow (DEADLINE: set by the job so the
# results are back and the VM destroyed inside the job's time limit)
lim=$(( ${RUN_MIN:-290} * 60 )); left=$(( DEADLINE - $(date +%s) )); [ "$left" -lt "$lim" ] && lim=$left
[ "$lim" -ge 300 ] || end no-time-left
nlist=$(grep -c '^[0-9]' "$LIST")
echo "running $nlist stars, $n at a time, at most $lim s ($(nproc) vCPU, $(free -g | awk '/Mem:/ { print $2 }') GB)"
phase "search $n"
start=$(date +%s)
grep -o '^[0-9]*' "$LIST" | timeout -k 60 "$lim" nice -n 19 xargs -P "$n" -I{} bash -c 'scripts/nasa_star.sh {} "$OUT" || true'
rc=${PIPESTATUS[1]}
el=$(( $(date +%s) - start ))
pkill -f octave-cli || true   # stars cut off by the time limit (their own timeouts run in other process groups)
{ echo "vultr_run stage $STAGE commit $SHA nproc $(nproc) njobs $n wall_s $el limit_s $lim timeout_rc $rc list $nlist"
  echo "octave $OCTV"; echo "kernel $(uname -r)"; lscpu | grep -m1 'Model name'; } > "$OUT/vultr_run.txt"
cat "$OUT/vultr_run.txt"
[ "$rc" = 124 ] && end search-time-limit
end search-finished
