#!/usr/bin/env bash
# Everything on one fresh Ubuntu 24.04 machine, as root, without a login anywhere.
#   LIMIT_HOURS=5 ./vm_all.sh        (keep it beside the other files of this folder)
# Best on 16 dedicated vCPUs, 64 GB memory, 100 GB or more NVMe.
#
# Steps run in order of importance. A step that fails or runs out of time does not stop
# the next one. RESULTS (default ~/results) is brought up to date every minute, so a
# machine that disappears still leaves the last state for whoever copies that folder.
# The grids stay in ~/ng_bench/grids; only their sha256 list goes into RESULTS.
set -uo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
work="${WORK:-$HOME/ng_bench}" results="${RESULTS:-$HOME/results}"
limit="${LIMIT_HOURS:-5}"
[[ $EUID == 0 ]] || { echo "run as root" >&2; exit 1; }
mkdir -p "$work" "$results/logs"
start=$(date +%s); end=$(( start + $(awk "BEGIN{print int($limit*3600)}") ))
threads=$(nproc)
S=representations/predictions/surfaces
P0332="PHerc0332/$S/20251211183505-surface-20260413222639-surface-m7-L2-th0.2"
PARIS4="PHercParis4/$S/20260411134726-surface-20260413222639-surface-m7-L2-th0.2"

collect() {
    local f
    for f in results.md results.json profile.md scaling.md scaling.json tsan.log asan.log; do
        [[ -f "$work/$f" ]] && cp -u "$work/$f" "$results/"
    done
    if [[ -d "$work/whole" ]]; then
        for f in results.md results.json; do
            [[ -f "$work/whole/$f" ]] && cp -u "$work/whole/$f" "$results/PHerc0332_whole_$f"
        done
    fi
    return 0
}
say() { echo "$(date -u +%FT%TZ) $*" | tee -a "$results/STATUS.txt"; }

# step NAME MINUTES command...   at most MINUTES, and never past the total limit
step() {
    local name="$1" minutes="$2" left code t0; shift 2
    left=$(( end - $(date +%s) ))
    if (( left < 120 )); then say "SKIPPED $name: total time limit"; return 1; fi
    (( minutes * 60 < left )) && left=$(( minutes * 60 ))
    say "start   $name (at most $(( left / 60 )) min)"
    t0=$(date +%s)
    timeout -k 30 "$left" "$@" > "$results/logs/$name.log" 2>&1; code=$?
    collect
    case $code in
        0) say "OK      $name, $(( $(date +%s) - t0 )) s" ;;
        124|137) say "TIMEOUT $name after $(( $(date +%s) - t0 )) s" ;;
        *) say "FAILED  $name (exit $code), see logs/$name.log" ;;
    esac
    return $code
}

( while sleep 60; do collect; done ) & collector=$!
trap 'kill $collector 2>/dev/null; collect' EXIT
{ date -u; lscpu; free -h; df -h "$work"; uname -a; cat /etc/os-release; } > "$results/machine.txt" 2>&1
( cd "$here" && find . -type f -print0 | sort -z | xargs -0 sha256sum ) > "$results/scripts.sha256"

export DEBIAN_FRONTEND=noninteractive
step packages 15 bash -c "apt-get update -q && apt-get install -y -q --no-install-recommends python3 git curl ca-certificates \
    clang libomp-dev libclang-rt-18-dev binutils linux-tools-generic && (apt-get install -y -q linux-tools-\$(uname -r) || true)"
if ! INSTALL=1 JOBS=$threads step build 80 bash "$here/build.sh" "$work"; then
    # The tests come last in build.sh: go on when both tools exist, but say so.
    if [[ -n "$(find "$work/build-old" -type f -name vc_gen_normalgrids 2>/dev/null)" &&
          -n "$(find "$work/build-new" -type f -name vc_gen_normalgrids 2>/dev/null)" ]]; then
        say "WARNING both tools exist but build.sh did not finish: unit tests NOT passed"
    else
        say "STOP: no build"; exit 1
    fi
fi
old="$(find "$work/build-old" -type f -name vc_gen_normalgrids | head -1)"
new="$(find "$work/build-new" -type f -name vc_gen_normalgrids | head -1)"
fast="$(find "$work/build-fast" -type f -name vc_gen_normalgrids 2>/dev/null | head -1)"
{ dpkg-query -W libblosc2-2t64 libblosc1 libzstd1 libopencv-core406t64 2>/dev/null; g++ --version | head -1
  grep -E 'CMAKE_BUILD_TYPE|CMAKE_CXX_FLAGS(_RELEASE)?:|VC_USE_LTO|VC_MARCH_NATIVE' "$work/build-new/CMakeCache.txt"
  ninja -C "$work/build-new" -t commands vc_gen_normalgrids | grep 'vc_gen_normalgrids.cpp' | tail -1; } > "$results/versions.txt" 2>&1

step bench 120 python3 "$here/bench.py" --work "$work" --threads "$threads" --reps 3
# The third commit drops out as soon as one check speaks against it.
judge() {
    if [[ -n "$fast" ]] && { ! grep -qs 'THIRD COMMIT (fast): KEEP' "$results/results.md" ||
            grep -qs 'THIRD COMMIT (fast): DROP' "$results"/*.md; }; then
        say "third commit DROPPED: later steps use commits 1 and 2 only"; fast=""
    fi
    versions=old,new; san=new
    [[ -n "$fast" ]] && { versions=old,new,fast; san=fast; }
    return 0
}
step profile 35 env THREADS="$threads" bash "$here/profile.sh" "$work"
judge

# One whole scroll, old against new, and against the grids the team published.
if step fetch_PHerc0332 20 python3 "$here/fetch_volume.py" "$P0332.zarr" "$work/0332.zarr"; then
    step whole_PHerc0332 45 python3 "$here/bench.py" --work "$work/whole" --old "$old" --new "$new" ${fast:+--fast "$fast"} \
        --whole "$work/0332.zarr" --threads "$threads" --reps 2 --budgets 512,2000
    step published_PHerc0332 25 bash -c "'${fast:-$new}' generate -i '$work/0332.zarr' -o '$work/grids/0332' \
        --prune-min-length-px 20 --chunk-budget-mib 2000 > /dev/null && \
        python3 '$here/check_published.py' '$work/grids/0332' '$P0332.normal-grids'"
    rm -rf "$work/0332.zarr" "$work/grids/0332"
fi

judge
step sanitizers 40 env VERSION="$san" JOBS="$threads" THREADS=8 bash "$here/sanitize.sh" "$work"
step fuzz 20 env SEED="$RANDOM" LAYER_SEED="$(( RANDOM * 100 ))" bash "$here/ci/run.sh" "$work/ci"
cp -r "$work/ci/report" "$results/small_checks" 2>/dev/null; rm -rf "$work/ci"
counts=1,2,4,8,12,16; (( threads < 16 )) && counts=1,2,4,8; (( threads < 8 )) && counts=1,2,4
step scaling 90 python3 "$here/scaling.py" --work "$work" --counts "$counts" --reps 2 --versions "$versions"
rm -rf "$work/build-tsan" "$work/build-asan"

if grep -qsE 'DIFFERENT: (old|new)|runs DIFFERENT' "$results"/*.md; then
    say "STOP: old and new grids differ somewhere, so no grids are made for others"; exit 1
fi

# The missing grids. Settings as in the team's published stores.
if step fetch_PHercParis4 45 python3 "$here/fetch_volume.py" "$PARIS4.zarr" "$work/paris4.zarr"; then
    out="$work/grids/$(basename "$PARIS4").normal-grids"
    # Made with the tool as it will be handed in: with commit 3 only if the bench kept it.
    tool="${fast:-$new}"
    say "grids are made with $tool"
    step grids_PHercParis4 150 "$tool" generate -i "$work/paris4.zarr" -o "$out" \
        --prune-min-length-px 20 --chunk-budget-mib 2000 --metrics-json "$results/PHercParis4_metrics.json"
    code=$?
    # An unfinished store is still hashed: the same run elsewhere can be compared with it.
    step hashes_PHercParis4 15 bash -c "cd '$out' && find . -name '*.grid' -print0 | sort -z | \
        xargs -0 -P $threads -n 200 sha256sum | sort -k2 | gzip > '$results/PHercParis4_grids.sha256.gz' && du -sb . && \
        cp metadata.json '$results/PHercParis4_metadata.json'"
    # The old tool on one layer of the same scroll must give the same files.
    (( code == 0 )) && step old_check_PHercParis4 15 bash -c "'$old' generate -i '$work/paris4.zarr' -o '$work/p4_old' \
        --direction xy --num-parts 99 --part-id 50 --prune-min-length-px 20 --preview-every 0 --chunk-budget-mib 8000 > /dev/null && \
        cd '$work/p4_old/xy' && n=0 && for f in *.grid; do cmp \"\$f\" '$out/xy/'\"\$f\" || exit 1; n=\$((n+1)); done && echo \"\$n of \$n grids same as old\""
fi
say "FINISHED after $(( ($(date +%s) - start) / 60 )) min. Copy $results"
