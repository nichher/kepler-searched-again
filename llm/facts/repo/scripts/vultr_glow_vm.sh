#!/bin/bash
# Runs ON the rented Vultr VM as root (copied there by scripts/vultr_glow.sh start, started detached).
# Glow (BEER phase-curve) search over lines GLOW_START .. GLOW_START+GLOW_COUNT-1 of GLOW_LIST:
# tools/analysis/glow_batch.py downloads each star's long-cadence light curves from the public MAST S3 mirror,
# runs glow_search on it and deletes the files. Settings from vultr.conf of the commit. docs/glow_full_run.md.
# Usage: vultr_glow_vm.sh REPO_URL BRANCH SHA DEADLINE_EPOCH
# Progress for the poller: /root/kr_phase (setup | clone | search N | done REASON); results in
# /root/out/<GLOW_STAGE>/ (candidates.csv, status.txt, batch_summary.json, vm_run.txt).
# No credentials of any kind are used or needed here (public repo over https, public light curves).
set -uo pipefail
REPO=$1 BRANCH=$2 SHA=$3 DEADLINE=$4
phase() { echo "$1" > /root/kr_phase.tmp && mv -f /root/kr_phase.tmp /root/kr_phase; echo "== $(date -u +%FT%TZ) $1"; }
end() { phase "done $1"; exit 0; }
phase setup
export DEBIAN_FRONTEND=noninteractive
timeout 600 cloud-init status --wait > /dev/null 2>&1 || true
A=(apt-get -q -o DPkg::Lock::Timeout=900)
timeout 1200 "${A[@]}" update > /root/apt.log 2>&1 || end apt-update-failed
timeout 1500 "${A[@]}" install -y --no-install-recommends git ca-certificates python3 python3-numpy python3-astropy \
  python3-scipy >> /root/apt.log 2>&1 || { tail -20 /root/apt.log; end apt-install-failed; }
python3 -c 'import numpy, astropy; from astropy.timeseries import LombScargle; print("numpy", numpy.__version__, "astropy", astropy.__version__)' \
  || end python-deps-missing
phase clone
git clone -q --depth 1 -b "$BRANCH" "$REPO" /root/kr || end clone-failed
cd /root/kr || end clone-failed
if [ "$(git rev-parse HEAD)" != "$SHA" ]; then   # the branch moved on since this run was pushed
  git fetch -q --depth 1 origin "$SHA" && git checkout -q --detach FETCH_HEAD || end checkout-failed
fi
[ "$(git rev-parse HEAD)" = "$SHA" ] || end wrong-commit
echo "commit $(git rev-parse HEAD)"
source vultr.conf
OUT=/root/out/$GLOW_STAGE; TMP=/root/glowtmp
rm -rf "$OUT" "$TMP"; mkdir -p "$OUT" "$TMP"
NCPU=$(nproc --all)   # before OMP_NUM_THREADS is set: GNU nproc honours it (the first smoke run got 1 worker)
export LC_ALL=C OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONWARNINGS=ignore
# workers: 1.5 per vCPU (each star waits ~1 s on S3 between CPU bursts), at most one per 1.2 GB of free RAM
memjobs=$(awk '/MemAvailable/ { print int(($2 / 1024 - 4000) / 1200) }' /proc/meminfo)
n=${GLOW_WORKERS:-$(( NCPU * 3 / 2 ))}; [ "$n" -gt "$memjobs" ] && n=$memjobs; [ "$n" -lt 1 ] && n=1
# no new star after RUN_MIN minutes or 3 min before the job's deadline; the stars in flight then finish (< 1 min)
now=$(date +%s); stop=$(( now + ${GLOW_RUN_MIN:-270} * 60 )); [ "$stop" -gt $(( DEADLINE - 180 )) ] && stop=$(( DEADLINE - 180 ))
[ $(( stop - now )) -ge 300 ] || end no-time-left
echo "lines $GLOW_START + $GLOW_COUNT of $GLOW_LIST, $n workers, no new star after $(date -u -d "@$stop" +%FT%TZ) ($NCPU vCPU, $(free -g | awk '/Mem:/ { print $2 }') GB)"
phase "search $n"
start=$(date +%s)
timeout -k 60 $(( stop - now + 600 )) python3 -I tools/analysis/glow_batch.py --list "$GLOW_LIST" --start "$GLOW_START" \
  --count "$GLOW_COUNT" --out "$OUT" --tmp "$TMP" --known data/known/dr25_koi_ephem.csv --workers "$n" \
  --fetch-threads "${GLOW_FETCH_THREADS:-6}" --deadline "$stop" > "$OUT/batch.log" 2>&1
rc=$?
el=$(( $(date +%s) - start ))
{ echo "vultr_glow stage $GLOW_STAGE commit $SHA nproc $NCPU workers $n wall_s $el rc $rc start $GLOW_START count $GLOW_COUNT"
  echo "python $(python3 -c 'import sys, numpy, astropy; print(sys.version.split()[0], "numpy", numpy.__version__, "astropy", astropy.__version__)')"
  echo "kernel $(uname -r)"; lscpu | grep -m1 'Model name'; } > "$OUT/vm_run.txt"
cat "$OUT/vm_run.txt"; tail -n 3 "$OUT/batch.log"
[ "$rc" = 0 ] || end "search-error-rc$rc"
end search-finished
