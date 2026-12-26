#!/usr/bin/env bash
# From a published surface prediction to traced patches, with the old and the new vc_gen_normalgrids.
#   LIMIT_HOURS=4.8 bash story/vm_story.sh        one fresh Ubuntu 24.04 machine, as root, no login anywhere
# A: PHerc0332 complete, both tools, 8 patches.  B: PHercParis4 (Scroll 1), the m7 prediction without published grids:
# new tool first, 8 patches, then the old tool for as long as time is left.  C: where the next steps spend their time.
# Results are small text files and two figures; grids stay on the machine, only their hashes leave it.
set -uo pipefail
here="$(cd "$(dirname "$0")" && pwd)"; laptop="$here/../laptop"; W=/root/story; R=/root/results; mkdir -p "$W" "$R/logs"; cp "$here"/* "$R/" 2>/dev/null
start=$(date +%s); end=$(( start + $(awk "BEGIN{print int(${LIMIT_HOURS:-4.8}*3600)}") )); T=$(nproc)
BUDGET=2000; S=representations/predictions/surfaces
P0332="PHerc0332/$S/20251211183505-surface-20260413222639-surface-m7-L2-th0.2"
PARIS4="PHercParis4/$S/20260411134726-surface-20260413222639-surface-m7-L2-th0.2"
commit=54e1f07ad8097953035351f4b1db834ee1d59c99; export DEBIAN_FRONTEND=noninteractive PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=$T
say() { echo "$(date -u +%FT%TZ) $*" | tee -a "$R/STATUS.txt"; }
step() { # NAME MINUTES command...
    local name="$1" m="$2" left code t0; shift 2; left=$(( end - $(date +%s) )); (( left < 90 )) && { say "SKIPPED $name: total time limit"; return 1; }
    (( m * 60 < left )) && left=$(( m * 60 )); say "start   $name (at most $(( left / 60 )) min)"; t0=$(date +%s.%N)
    timeout -k 30 "$left" "$@" > "$R/logs/$name.log" 2>&1; code=$?; t0=$(awk "BEGIN{printf \"%.1f\", $(date +%s.%N) - $t0}")
    case $code in 0) say "OK      $name, $t0 s"; echo "$name $t0" >> "$R/times.txt";; 124|137) say "TIMEOUT $name after $t0 s";; *) say "FAILED  $name (exit $code): $(tail -n 1 "$R/logs/$name.log" | cut -c1-200)";; esac; return $code; }
{ date -u; lscpu; free -h; df -h /root; uname -a; } > "$R/machine.txt" 2>&1
trap '"$W/v/bin/python" "$here/story.py" summary "$R" > "$R/SUMMARY.md" 2>&1' EXIT

step packages 20 bash -c "apt-get update -q && apt-get install -y -q --no-install-recommends build-essential cmake git curl ca-certificates ninja-build pkg-config qt6-base-dev libboost-program-options-dev \
    libceres-dev libsuitesparse-dev libopencv-dev libopencv-contrib-dev libblosc-dev libblosc2-dev libzstd-dev libcurl4-openssl-dev libconcurrentqueue-dev nlohmann-json3-dev libavahi-client-dev \
    libsqlite3-dev libssl-dev liblz4-dev libtiff-dev libpng-dev libjpeg-dev zlib1g-dev libopenblas-dev liblapack-dev liblapacke-dev libomp-dev gfortran libscotch-dev libscotchmetis-dev libhwloc-dev \
    python3-venv time linux-tools-generic && (apt-get install -y -q linux-tools-\$(uname -r) || true)" || exit 1
step python 8 bash -c "python3 -m venv '$W/v' && '$W/v/bin/pip' install -q numpy pillow numcodecs matplotlib" || exit 1
PY="$W/v/bin/python"; sysctl -q kernel.perf_event_paranoid=1 2>/dev/null
tree() { # old|new
    git init -q "$W/$1"; cd "$W/$1"; git remote add origin https://github.com/ScrollPrize/villa.git; git fetch -q --depth 1 --filter=blob:none origin "$commit"
    git sparse-checkout set volume-cartographer vc_reader vc_object_store vesuvius/src/vc3d_fiber_format spiral-fitting; git checkout -q FETCH_HEAD
    if [ "$1" = new ]; then git -c user.name=x -c user.email=x@example.com am -q "$here"/../patches/normal-grids/*.patch; fi; }
build() { set -e; tree old; tree new
    for v in old new; do t=vc_gen_normalgrids; [ $v = old ] && t="$t vc_grow_seg_from_seed"
        cmake -S "$W/$v/volume-cartographer" -B "$W/build-$v" -G Ninja -DCMAKE_BUILD_TYPE=Release -DBLA_VENDOR=OpenBLAS -DVC_BUILD_APPS=ON -DVC_BUILD_FLATBOI=OFF -DVC_BUILD_PYTHON=OFF -DVC_TESTING=OFF -DVC_READER_ENABLE_CUDA=OFF
        cmake --build "$W/build-$v" --parallel "$T" --target $t; done; }
export -f tree build; export here W T commit
step build 60 bash -c build || exit 1
old="$W/build-old/bin/vc_gen_normalgrids" new="$W/build-new/bin/vc_gen_normalgrids" grow="$W/build-old/bin/vc_grow_seg_from_seed"

grids() { # SCROLL old|new DIRECTION MINUTES
    local tool="$new"; [ "$2" = old ] && tool="$old"
    # The whole prediction is read once before, so both tools find it in memory.
    step "grids_$1_$2_$3" "$4" /usr/bin/time -f "%M KB peak" -o "$R/logs/peak_$1_$2_$3" "$tool" generate -i "$W/$1.zarr" -o "$W/g_$1_$2_$3" --direction "$3" \
        --prune-min-length-px 20 --chunk-budget-mib $BUDGET --metrics-json "$R/metrics_$1_$2_$3.json" || return 1
    mkdir -p "$W/grids_$1_$2"; ln -sfn "$W/g_$1_$2_$3/$3" "$W/grids_$1_$2/$3"; cp "$W/g_$1_$2_$3/metadata.json" "$W/grids_$1_$2/"
    ( cd "$W/g_$1_$2_$3" && find "$3" -name '*.grid' -print0 | sort -z | xargs -0 -P "$T" -n 200 sha256sum | sort -k2 > "$W/sha_$1_$2_$3" ); }
same() { # SCROLL DIRECTION
    local n; n=$(wc -l < "$W/sha_$1_new_$2"); if cmp -s "$W/sha_$1_old_$2" "$W/sha_$1_new_$2"; then echo "$1 $2 SAME $n" >> "$R/same.txt"; else echo "$1 $2 DIFFERENT" >> "$R/same.txt"; say "DIFFERENT GRIDS $1 $2"; fi; }
warm() { find "$W/$1.zarr/0" -type f -print0 | xargs -0 -P 8 -n 500 cat > /dev/null; }

# A. one complete scroll, both tools, and the patches traced with each set of grids
if step fetch_0332 20 python3 "$laptop/fetch_volume.py" "$P0332.zarr" "$W/0332.zarr"; then
    warm 0332; for d in xy xz yz; do grids 0332 new $d 20; grids 0332 old $d 25 && same 0332 $d; done
    step patches_0332 40 "$PY" "$here/story.py" patches "$grow" "$W/0332.zarr" 9.596 "$R/patches_0332.json" "$W/p_0332" "$W/grids_0332_old" "$W/grids_0332_new"
    step figures_0332 5 "$PY" "$here/figure.py" slice "$W/0332.zarr" "$W/p_0332" "$R/patches_0332.json" "$R/patch_0332.png" "PHerc0332"
fi
# C. what the next step does with its time (one patch, one thread, as VC3D starts it)
step perf_grow 15 bash -c "cd '$W' && p=\$(ls /usr/lib/linux-tools*/perf /usr/bin/perf 2>/dev/null | head -1) && \"\$p\" record -o grow.perf -F 199 -g -- \$(cat '$W/p_0332/command.txt') > /dev/null && \"\$p\" report -i grow.perf --no-children -g none --stdio 2>/dev/null | grep -v '^#' | grep -v '^\$' | head -40"
flatten() { set -e; cmake -S "$W/old/volume-cartographer" -B "$W/build-flat" -G Ninja -DCMAKE_BUILD_TYPE=Release -DBLA_VENDOR=OpenBLAS -DVC_BUILD_APPS=ON -DVC_BUILD_FLATBOI=ON -DVC_BUILD_PYTHON=OFF -DVC_TESTING=OFF -DVC_READER_ENABLE_CUDA=OFF
    cmake --build "$W/build-flat" --parallel "$T" --target flatboi; f=$(find "$W/build-flat" -type f -name flatboi -perm -u+x | head -1); p=$(cat "$W/p_0332/best.txt"); /usr/bin/time -f "flatboi %e s wall %U s CPU %M KB" "$f" "$p" --output="$W/flat"; }
export -f flatten; step flatten 25 bash -c flatten

# B. Scroll 1: the grids nobody has published yet
if step fetch_paris4 40 python3 "$laptop/fetch_volume.py" "$PARIS4.zarr" "$W/paris4.zarr"; then
    warm paris4; done_new=1; for d in xy xz yz; do grids paris4 new $d 60 || done_new=0; done
    if (( done_new )); then
        cat "$W"/sha_paris4_new_{xy,xz,yz} | gzip > "$R/PHercParis4_grids.sha256.gz"; cp "$W/grids_paris4_new/metadata.json" "$R/PHercParis4_metadata.json"
        du -Lsb "$W/grids_paris4_new"/{xy,xz,yz} > "$R/PHercParis4_bytes.txt"
        step patches_paris4 40 "$PY" "$here/story.py" patches "$grow" "$W/paris4.zarr" 9.6 "$R/patches_paris4.json" "$W/p_paris4" "$W/grids_paris4_new"
    fi
    for d in xy xz yz; do grids paris4 old $d 200 && same paris4 $d; done
fi
"$PY" "$here/figure.py" bars "$R" "$R/times.png" > "$R/logs/bars.log" 2>&1
say "FINISHED after $(( ($(date +%s) - start) / 60 )) min"
