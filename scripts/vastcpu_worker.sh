#!/bin/bash
# Vast CPU batch, machine side (docs: .github/workflows/vast-cpu.yml). Runs ON the rented machine; it never sees any
# token. Layout (uploaded by scripts/vastcpu_machine.sh): /root/job/trees/<tree>/ = git archive of one pinned commit,
# /root/job/queue.txt = jobs appended by the controller, one per line: "ID TREE KIND SET KIC".
#   KIND tv : bash scripts/tps_veto_shard.sh SET KIC /root/out/tv-SET   (same env as .github/workflows/tps-veto.yml)
#   KIND n01: bash scripts/search_star.sh KIC /root/out/n01             (same env as .github/workflows/n01-search.yml)
#   KIND ntps: NASA TPS (Octave) of ONE trial duration SET=dDUR of star KIC: bash scripts/nasa_star.sh KIC /root/out/ntps-dDUR (tree ntps = n01-oracle-run)
# Every finished job writes /root/job/done/ID (its exit code); the controller pulls /root/out + done/ + logs/ often.
# Usage: vastcpu_worker.sh setup        (toolchain + NASA code + build in every tree; touches /root/job/setup_ok)
#        vastcpu_worker.sh run SLOTS    (dispatcher: heavy jobs (tv cmp, n01) use 4 slots / 4 threads, light ones 1)
set -u
J=/root/job
weight() { case "$1/$2" in tv/cmp|n01/*) echo 4;; *) echo 1;; esac; }   # ntps (NASA TPS, one trial duration of one star): 1 core

setup() {
  export DEBIAN_FRONTEND=noninteractive
  mkdir -p /usr/share/info && touch /usr/share/info/dir   # install-info postinst fails without it in minimized images (try 2)
  rm -f /etc/apt/sources.list.d/cuda*.list /etc/apt/sources.list.d/nvidia*.list 2>/dev/null   # CUDA repo not needed (CPU only)
  PK="build-essential octave octave-dev octave-statistics octave-signal libfftw3-dev liblapack-dev libblas-dev python3-numpy python3-astropy bc git curl time ca-certificates"
  AO="-y -qq -o Dpkg::Use-Pty=0 -o Dpkg::Options::=--force-confdef -o Dpkg::Options::=--force-confold"
  { apt-get update -qq && { apt-get install $AO $PK \
      || { echo "apt retry: neutralising failing install-info postinst"; printf '#!/bin/sh\nexit 0\n' > /var/lib/dpkg/info/install-info.postinst
           dpkg --configure -a; apt-get install -f $AO && apt-get install $AO $PK; }; }; } > $J/apt.log 2>&1 \
    || { echo "apt failed"; tr '\r' '\n' < $J/apt.log | grep -vE '^\(Reading database' | grep -E '^(E:|W:|dpkg)|rror' | tail -15; tr '\r' '\n' < $J/apt.log | grep -vE '^\(Reading database' | tail -15; exit 1; }
  for t in $J/trees/*/; do
    if [ "$(basename "$t")" = ntps ]; then   # NASA TPS under Octave (scripts/nasa_star.sh), CPU mex only, as on the Oracle runner
      ( cd "$t" && bash scripts/get_nasa_code.sh > build_nasa.log 2>&1 && make mex-cpu > build.log 2>&1 ) \
        || { echo "build failed in $t"; tail -30 "$t/build.log" "$t/build_nasa.log" 2>/dev/null; exit 1; }
      continue
    fi
    ( cd "$t" && bash scripts/get_nasa_code.sh > build_nasa.log 2>&1 && make all kr_search_cpu prefold-shims > build.log 2>&1 \
        && ln -sf kr_search_cpu build/kr_search ) || { echo "build failed in $t"; tail -30 "$t/build.log" "$t/build_nasa.log" 2>/dev/null; exit 1; }
  done
  touch $J/setup_ok; echo "setup ok $(date -u +%FT%TZ)"
}

job() {   # ID TREE KIND SET KIC WEIGHT
  local id=$1 tree=$2 kind=$3 set=$4 kic=$5 w=$6 rc
  cd "$J/trees/$tree" || { echo 97 > $J/done/$id; return; }
  export OMP_NUM_THREADS=$w OPENBLAS_NUM_THREADS=1 KR_FAST_MEX=1 KR_GAPFILL_MEX=1 KR_GAPFILL_MODE=c OCT_TIMEOUT=9000
  case "$kind" in
    tv)  SEARCH_TIMEOUT=18500 KR_VETO_MAX_S=600 WORK_ROOT=/root/w/tv-$set bash scripts/tps_veto_shard.sh "$set" "$kic" /root/out/tv-$set ;;
    n01) SEARCH_TIMEOUT=15000 WORK_ROOT=/root/w/n01 bash scripts/search_star.sh "$kic" /root/out/n01 ;;
    ntps) # SET = dDUR (trial pulse duration in hours): NASA's TPS searching that one duration only (KR_TPS_SEARCH_DURATIONS).
          # Durations are NOT independent in TPS: the positive-outlier haircut is computed only at the first duration
          # (kPulse==1) and its filled flux carries forward, and the dropout detection uses all durations. So the front
          # end (stitching, CDPP, haircut, dropouts) runs the full 14-duration list exactly as a full run; only the search
          # is restricted (tests/octave/gate3b/shims/get_min_search_period_days.m). Remaining difference from a full run:
          # TPS searches 15 h -> 1.5 h and raises a star's threshold to the MES of a candidate found at a longer duration;
          # a split job always uses 7.1 (only matters when a longer duration has a candidate; the merge keeps the best).
          # Env as scripts/nasa_run.sh (no KR_FAST_MEX / gapfill mex); result /root/out/ntps-dDUR/stars/KIC.txt
          unset KR_FAST_MEX KR_GAPFILL_MEX KR_GAPFILL_MODE KR_TPS_DURATIONS
          LC_ALL=C KR_FAST_TPS=1 KR_MEX_LOG=1 KR_INVERT=0 FORCE=1 KR_TPS_SEARCH_DURATIONS="${set#d}" OCT_TIMEOUT=${NTPS_OCT_TIMEOUT:-19000} \
            WORK_ROOT=/root/w/ntps-$set bash scripts/nasa_star.sh "$kic" /root/out/ntps-$set ;;
    *)   echo "unknown kind $kind"; false ;;
  esac > $J/logs/$id.log 2>&1; rc=$?
  rm -rf "/root/w/$kind-$set/$kic" "/root/w/n01/$kic" "/root/w/ntps-$set/$kic" 2>/dev/null
  echo "$rc $(date -u +%FT%TZ)" > $J/done/$id.tmp && mv $J/done/$id.tmp $J/done/$id
}

run() {
  local SLOTS=$1 used pid w f id tree kind set kic
  mkdir -p $J/claim $J/done $J/logs $J/running /root/out /root/w; touch $J/queue.txt
  echo "dispatcher start $(date -u +%FT%TZ) slots $SLOTS" ; touch $J/dispatcher_started
  while [ ! -f $J/stop ]; do
    used=0
    for f in $J/running/*; do
      [ -e "$f" ] || continue
      read -r pid w < "$f"
      if kill -0 "$pid" 2>/dev/null; then used=$((used + w)); else rm -f "$f"; fi
    done
    while read -r id tree kind set kic; do                      # FIFO: the first job that does not fit waits
      [ -n "${kic:-}" ] || continue
      [ -e "$J/claim/$id" ] && continue
      w=$(weight "$kind" "$set")
      if [ $((used + w)) -gt "$SLOTS" ] && [ "$used" -gt 0 ]; then break; fi
      touch "$J/claim/$id"
      job "$id" "$tree" "$kind" "$set" "$kic" "$w" &
      echo "$! $w" > "$J/running/$id"; used=$((used + w))
    done < $J/queue.txt
    sleep 5
  done
}

case "${1:-}" in
  setup) setup ;;
  run) run "${2:?SLOTS}" ;;
  *) echo "usage: $0 setup | run SLOTS"; exit 2 ;;
esac
