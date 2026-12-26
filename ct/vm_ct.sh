#!/usr/bin/env bash
# Third run: proof of the faster loop, then test C, on one fresh Ubuntu 24.04 machine, as root, without a login anywhere. LIMIT_HOURS=4.8 bash ct/vm_ct.sh
# Every result file is written as soon as it exists; /root/results is
# copied away every 90 s by the launcher, so a machine that disappears leaves the finished part. Scans stay in /root/ctwork.
set -uo pipefail
here="$(cd "$(dirname "$0")" && pwd)"; R=/root/results; W=/root/ctwork; mkdir -p "$R/logs" "$W"; limit="${LIMIT_HOURS:-4.5}"; start=$(date +%s); end=$(( start + $(awk "BEGIN{print int($limit*3600)}") ))
export CT_WORK=$W CT_OUT=$R CT_PROJ=/root/proj CT_TOOL=/root/tool_new CT_END=$end PYTHONDONTWRITEBYTECODE=1
VILLA=54e1f07ad8097953035351f4b1db834ee1d59c99
say() { echo "$(date -u +%FT%TZ) $*" | tee -a "$R/STATUS.txt"; }
step() { # NAME MINUTES command...
    local name="$1" m="$2" left code t0; shift 2; left=$(( end - $(date +%s) )); (( left < 90 )) && { say "SKIPPED $name: total time limit"; return 1; }; (( m * 60 < left )) && left=$(( m * 60 ))
    say "start   $name (at most $(( left / 60 )) min)"; t0=$(date +%s); timeout -k 30 "$left" "$@" > "$R/logs/$name.log" 2>&1; code=$?
    case $code in 0) say "OK      $name, $(( $(date +%s) - t0 )) s";; 124|137) say "TIMEOUT $name after $(( $(date +%s) - t0 )) s";; *) say "FAILED  $name (exit $code): $(tail -n 1 "$R/logs/$name.log" | cut -c1-200)";; esac; return $code; }
{ date -u; lscpu; free -h; df -h /root; uname -a; } > "$R/machine.txt" 2>&1; ( cd "$here" && sha256sum -- * ) > "$R/scripts.sha256"; ( cd "$here" && sha256sum -c RULES_CDE.sha256 ) || { say "STOP: rules changed"; exit 1; }
( while sleep 60; do python3 "$here/summary.py" "$R" > "$R/SUMMARY.tmp" 2>/dev/null && mv "$R/SUMMARY.tmp" "$R/SUMMARY.md"; { date -u; uptime; free -m | sed -n 2p; df -h /root | tail -1; } >> "$R/logs/load.txt"; done ) & side=$!
trap 'kill $side 2>/dev/null; python3 "$here/summary.py" "$R" > "$R/SUMMARY.md"' EXIT
export DEBIAN_FRONTEND=noninteractive
step packages 15 bash -c "apt-get update -q && apt-get install -y -q --no-install-recommends python3-venv git ca-certificates curl build-essential cmake ninja-build pkg-config libceres-dev libfftw3-dev libhdf5-dev libopenjp2-7-dev libblosc-dev libblosc2-dev \
    nlohmann-json3-dev libtiff-dev libpng-dev libjpeg-dev libsqlite3-dev libcurl4-openssl-dev liblz4-dev libzstd-dev zlib1g-dev libboost-dev libconcurrentqueue-dev" || exit 1
step python 8 bash -c "python3 -m venv /root/v && /root/v/bin/pip install -q --only-binary=:all: -r '$here/requirements.txt'" || exit 1
P=/root/v/bin/python; cd "$here"
build() { set -e; mkdir -p /root/villa; cd /root/villa; [ -d .git ] || git init -q; git remote add origin https://github.com/ScrollPrize/villa.git 2>/dev/null || true; git sparse-checkout set foundation/vc_tomography vc_reader; git fetch -q --depth 1 --filter=blob:none origin "$1"; git checkout -q FETCH_HEAD
    cmake -S foundation/vc_tomography -B /root/build -G Ninja -DCMAKE_BUILD_TYPE=Release -DVC_TOMOGRAPHY_CUDA=OFF -DVC_TOMOGRAPHY_PYTHON=OFF -DVC_TOMOGRAPHY_OPENJPH=OFF -DBUILD_TESTING=OFF; ninja -C /root/build vc_tomography_reconstruct; [ -z "$(git status --porcelain --untracked-files=no)" ]; cp /root/build/vc_tomography_reconstruct /root/tool_old
    git apply "$2/0005-ct-backprojection.diff"; grep -q backproject_block foundation/vc_tomography/src/cpu/backproject.cpp; ninja -C /root/build vc_tomography_reconstruct; cp /root/build/vc_tomography_reconstruct /root/tool_new; ! cmp -s /root/tool_old /root/tool_new; }
export -f build
"$P" mirror.py /root/proj > "$R/logs/mirror.log" 2>&1 & mirror=$!
cp "$here/prior_C_prep.json" "$R/C_prep.json"; mkdir -p "$W"
main() {
    step selftest_cores 3 "$P" test_cores.py || { say "STOP: the tool would not get the cores"; return; }
    OMP_NUM_THREADS=4 step selftest_c 10 "$P" test_c.py || { say "STOP: self-test"; return; }
    step build 40 bash -c "build $VILLA '$here'" || { say "STOP: no build"; return; }
    step tooltest 15 "$P" test_tool.py "$CT_TOOL" /root || { say "STOP: tool self-test"; return; }
    wait "$mirror"; say "frames: $(tail -n1 "$R/logs/mirror.log")"; [ "$(tail -n1 "$R/logs/mirror.log" | cut -c1-3)" = all ] || { say "STOP: frames not complete"; return; }
    step proof 50 "$P" proof.py /root/tool_old /root/tool_new
    step variants 35 "$P" c_run.py variants || return
    step slab 60 "$P" c_run.py slab; grep -q '"verdict": "\(PASS\|SIMILAR\)"' "$R/C_slab.json" 2>/dev/null || { say "C stop: rebuild not confirmed against the published volume: no noise number"; return; }
    step final_1 3 "$P" c_run.py final; step measured 10 "$P" c_run.py measured
    if (( $(date +%s) - start < 5400 )); then step slab2 25 "$P" c_run.py slab 2; else say "second height left out: time"; fi; step final_c 3 "$P" c_run.py final; }
main
say "ended"
