#!/usr/bin/env bash
# old / new / fast on this machine: unit tests, two fuzz tests, and the same .grid files
# from a small real crop (48 chunks of PHerc0211, 13 MB). ./run.sh WORKDIR
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"; laptop="$(dirname "$here")"
work="$1"; mkdir -p "$work/report"; work="$(cd "$work" && pwd)"; report="$work/report"
commit=54e1f07ad8097953035351f4b1db834ee1d59c99
{ uname -a; date -u; } > "$report/machine.txt"
for v in old new fast; do
    if [[ ! -d "$work/$v" ]]; then
        git init -q "$work/$v"; git -C "$work/$v" remote add origin https://github.com/ScrollPrize/villa.git
        git -C "$work/$v" fetch -q --depth 1 --filter=blob:none origin "$commit"
        git -C "$work/$v" sparse-checkout set volume-cartographer vc_reader vc_object_store
        git -C "$work/$v" checkout -q FETCH_HEAD
        [[ $v == old ]] || git -C "$work/$v" apply "$laptop/0001-decode-once.diff" "$laptop/0002-thin-occupied-part.diff"
        [[ $v == fast ]] && git -C "$work/$v" apply "$laptop/0003-faster-thinning.diff"
    fi
done
args=(); cxx=g++; threads="$(getconf _NPROCESSORS_ONLN)"
omp=(-fopenmp); omplib=(); cv=()
if [[ "$(uname -s)" == Darwin ]]; then
    b="$(brew --prefix)"; cxx="$b/opt/llvm/bin/clang++"
    omp=(-fopenmp -I"$b/opt/libomp/include"); omplib=(-L"$b/opt/libomp/lib")
    # Homebrew's OpenCV keeps its headers in include/opencv5 (or opencv4): look, don't guess.
    keg="$(cd "$b/opt/opencv" && pwd -P)"
    header="$(find "$keg/include" -path '*/opencv2/core/mat.hpp' | head -1)"
    [[ -n "$header" ]] || { echo "no opencv2/core/mat.hpp in $keg; it holds:" >&2; ls "$keg" "$keg/include" >&2; exit 1; }
    cv=(-I"${header%/opencv2/core/mat.hpp}" -I"$b/include" -L"$keg/lib")
    echo "OpenCV: $keg" >> "$report/machine.txt"
    export PKG_CONFIG_PATH="$b/lib/pkgconfig:$b/opt/sqlite/lib/pkgconfig"
    args=(-DCMAKE_C_COMPILER="$b/opt/llvm/bin/clang" -DCMAKE_CXX_COMPILER="$cxx" -DCMAKE_PREFIX_PATH="$b;$b/opt/opencv;$b/opt/sqlite"
          -DOpenMP_C_FLAGS=-fopenmp -DOpenMP_CXX_FLAGS=-fopenmp -DOpenMP_C_LIB_NAMES=omp -DOpenMP_CXX_LIB_NAMES=omp
          -DOpenMP_C_INCLUDE_DIR="$b/opt/libomp/include" -DOpenMP_CXX_INCLUDE_DIR="$b/opt/libomp/include"
          -DOpenMP_omp_LIBRARY="$b/opt/libomp/lib/libomp.dylib")
fi
"$cxx" --version | head -1 >> "$report/machine.txt"

if [[ "$(uname -s)" != Darwin ]]; then
    read -r -a cv <<< "$(pkg-config --cflags opencv4) $(pkg-config --libs-only-L opencv4)"
fi

# 1. Thinning, original against changed, in one program.
o="$work/fuzz"; mkdir -p "$o"; objs=()
for v in old fast; do
    name=(); [[ $v == old ]] && name=(-Dvcr=vcr_old)
    for f in thinning/trace thinning/history thinning/distance distance/manhattan; do
        "$cxx" -std=c++20 -O3 ${name[@]+"${name[@]}"} -I"$work/$v/vc_reader/include" -c "$work/$v/vc_reader/src/cpp/$f.cpp" -o "$o/$v-$(basename $f).o"
        objs+=("$o/$v-$(basename $f).o")
    done
done
# Rename inside the old headers: compilers take two equal files with "#pragma once" for one.
for v in orig new; do
    mkdir -p "$o/inc/$v/vc_reader/include/vc_reader"; from=fast; [[ $v == orig ]] && from=old
    for h in thinning distance_transform; do
        cp "$work/$from/vc_reader/include/vc_reader/$h.hpp" "$o/inc/$v/vc_reader/include/vc_reader/"
    done
done
perl -pi -e 's/\bvcr\b/vcr_old/g' "$o"/inc/orig/vc_reader/include/vc_reader/*.hpp
cp "$here/thin/"* "$o/inc/"
"$cxx" -std=c++23 -O2 -I"$o/inc" "$o/inc/fuzz.cpp" "${objs[@]}" -o "$o/thin"
"$o/thin" 3000 "${SEED:-20261225}" | tail -3 | tee "$report/fuzz_thinning.txt"

# 2. Layer reading and cropping, old against new, with an in-memory stand-in for the reader.
mkdir -p "$o/layer/real/vc_reader"; cp -r "$here/layer/"* "$o/layer/"
cp "$work/new/vc_reader/include/vc_reader/thinning.hpp" "$work/new/vc_reader/include/vc_reader/distance_transform.hpp" "$o/layer/real/vc_reader/"
cp "$work/new/volume-cartographer/core/include/vc/core/util/NormalGridGenerate.hpp" "$o/layer/new.hpp"
src="$work/new/vc_reader/src/cpp"
"$cxx" -std=c++23 -O2 "${omp[@]}" -I"$o/layer" -I"$o/layer/stub" -I"$o/layer/real" ${cv[@]+"${cv[@]}"} \
    "$o/layer/fuzz.cpp" "$src"/thinning/{trace,distance,history}.cpp "$src/distance/manhattan.cpp" \
    -o "$o/fuzz_layer" ${omplib[@]+"${omplib[@]}"} -lopencv_core
"$o/fuzz_layer" "${LAYER_SEED:-900000}" "$(( ${LAYER_SEED:-900000} + 600 ))" | tail -2 | tee "$report/fuzz_layer.txt"

# 3. The real tool: unit tests, then all three directions of a real crop.
python3 "$here/crop.py" "$work/crop.zarr"
for v in old new fast; do
    JOBS="$threads" bash "$laptop/mini_build.sh" "$work/$v" "$work/build-$v" ${args[@]+"${args[@]}"} > "$report/build-$v.log" 2>&1 ||
        { tail -40 "$report/build-$v.log"; exit 1; }
    for t in test_normal_grid_generate test_native_thinning; do
        "$work/build-$v/$t" > "$report/$v-$t.txt" 2>&1 && echo "$v $t passed" | tee -a "$report/summary.txt"
    done
    rm -rf "$work/out-$v"
    "$work/build-$v/vc_gen_normalgrids" generate -i "$work/crop.zarr" -o "$work/out-$v" --prune-min-length-px 20 \
        --sparse-volume 8 --chunk-budget-mib 64 > "$report/run-$v.log" 2>&1
    python3 - "$work/out-$v" "$report/$v.sha256" <<'X'
import hashlib, sys
from pathlib import Path
root = Path(sys.argv[1])
lines = [f'{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.relative_to(root)}' for p in sorted(root.rglob('*.grid'))]
Path(sys.argv[2]).write_text('\n'.join(lines) + '\n')
full = sum(p.stat().st_size > 0 for p in root.rglob('*.grid'))
print(sys.argv[2].rsplit('/', 1)[-1], len(lines), 'grids,', full, 'not empty, all:', hashlib.sha256('\n'.join(lines).encode()).hexdigest()[:16])
X
done | tee -a "$report/summary.txt"
cmp "$report/old.sha256" "$report/new.sha256"
cmp "$report/old.sha256" "$report/fast.sha256"
echo "ALL THREE WRITE THE SAME GRIDS on $(uname -sm)" | tee -a "$report/summary.txt"
