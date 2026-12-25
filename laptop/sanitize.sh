#!/usr/bin/env bash
# Thread, address and undefined-behaviour checks of the patched tool on one small real layer.
#   ./sanitize.sh [WORKDIR]     needs build.sh and one bench.py run (for the data)
# ThreadSanitizer needs an OpenMP runtime that tells it about barriers: clang with libomp
# and its Archer plug-in. With gcc's libgomp every parallel loop looks like a race (false
# alarms), so gcc is used only for AddressSanitizer + UBSan.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
work="${1:-$HOME/ng_bench}"
jobs="${JOBS:-4}" threads="${THREADS:-8}"
command -v clang >/dev/null || { echo "Missing. Run once:  sudo apt-get install -y clang libomp-dev" >&2; exit 1; }
llvm="$(clang -dumpversion | cut -d. -f1)"
# Package names differ between releases (libclang-rt-18-dev on 24.04), so look for the files.
missing=()
compgen -G "$(clang -print-resource-dir)/lib/*/libclang_rt.tsan*.a" >/dev/null || missing+=("libclang-rt-$llvm-dev")
archer="$(find "/usr/lib/llvm-$llvm/lib" -name 'libarcher.so*' 2>/dev/null | sort -V | tail -1)"
[[ -n "$archer" ]] || missing+=("libomp-$llvm-dev")
if (( ${#missing[@]} )); then
    echo "Missing. Run once:  sudo apt-get install -y ${missing[*]}" >&2; exit 1
fi
volume="$work/0211.zarr"
if [[ ! -f "$volume/0/.zarray" ]]; then   # 107 MB: one chunk layer of PHerc0211
    python3 -c "import sys; from pathlib import Path; sys.path.insert(0, sys.argv[1]); import bench
bench.LAYERS = [('xy', 0, 50)]; bench.fetch(Path(sys.argv[2]))" "$here" "$work"
fi
[[ -f "$work/crop.zarr/0/.zarray" ]] || python3 "$here/ci/crop.py" "$work/crop.zarr"
export TSAN_OPTIONS="ignore_noninstrumented_modules=1 halt_on_error=0 exitcode=66"
export ASAN_OPTIONS="detect_leaks=1 exitcode=67" UBSAN_OPTIONS="print_stacktrace=1 halt_on_error=1"

# Control: the set-up must find a planted race and accept a correct loop, or its silence means nothing.
c="$(mktemp -d)"; trap 'rm -rf "$c"' EXIT
cat > "$c/t.cpp" <<'X'
#include <cstdio>
int main(int argc, char**) {
    long bad = 0, good = 0;
    #pragma omp parallel for num_threads(4)
    for (int i = 0; i < 100000; ++i) { if (argc > 1) ++bad; }
    #pragma omp parallel for num_threads(4) reduction(+:good)
    for (int i = 0; i < 100000; ++i) ++good;
    std::printf("%ld %ld\n", bad, good);
}
X
# Newer kernels place memory where the checkers do not expect it: switch that off for our runs.
fixed=(); setarch "$(uname -m)" -R true 2>/dev/null && fixed=(setarch "$(uname -m)" -R)
clang++ -O1 -g -fsanitize=thread -fopenmp=libomp "$c/t.cpp" -o "$c/t"
export OMP_TOOL_LIBRARIES="$archer"
"${fixed[@]}" "$c/t" >/dev/null 2>&1 || { echo "CONTROL FAILED: false alarm on a correct loop" >&2; exit 1; }
if "${fixed[@]}" "$c/t" race >/dev/null 2>&1; then echo "CONTROL FAILED: planted race not found" >&2; exit 1; fi
echo "control passed: planted race found, correct loop clean"

# mini_build.sh compiles just the tool, its core files and the reader library, all of them
# instrumented. The reader is a copy: clang cannot capture structured
# bindings inside OpenMP code, so three lines are rewritten there without changing meaning.
# VERSION=fast checks the build with the third commit as well.
source="$work/${VERSION:-new}"
p="$work/san"; rm -rf "$p"; mkdir -p "$p"
cp -r "$source/vc_reader" "$p/vc_reader"
python3 - "$p/vc_reader/src/cpp" <<'X'
import sys
from pathlib import Path
root = Path(sys.argv[1])
for name, old, new in (
    ('transforms/cpu/spatial.hpp', 'auto [p,chosen,strength,sigma,smooth]=sheet_parameters(t,s,r);',
     'auto sp_=sheet_parameters(t,s,r); auto& p=sp_.parameters; auto& chosen=sp_.chosen; auto& strength=sp_.strength; auto& sigma=sp_.sigma; auto& smooth=sp_.smooth;'),
    ('transforms/core.hpp', 'for (const auto& [name, f] : s) {\n',
     'for (const auto& nf_ : s) { const auto& name = nf_.first; const auto& f = nf_.second;\n'),
    ('zarr_storage.hpp', 'const auto [path, position] = location(key);\n        if (!http_) {\n            if (position) {\n                LocalShard shard(utf8Path(path), layout_);\n                if (shard.index.empty()) return std::nullopt;\n                const auto entry = layout_.entry(shard.index, *position, shard.total);\n                if (!entry) return std::nullopt;\n                return decode_channels',
     'const auto loc_ = location(key); const auto& path = loc_.first; const auto& position = loc_.second;\n        if (!http_) {\n            if (position) {\n                LocalShard shard(utf8Path(path), layout_);\n                if (shard.index.empty()) return std::nullopt;\n                const auto entry = layout_.entry(shard.index, *position, shard.total);\n                if (!entry) return std::nullopt;\n                return decode_channels')):
    text = (root / name).read_text()
    assert old in text, name
    (root / name).write_text(text.replace(old, new, 1))
X
status=0
for kind in ${KINDS:-tsan asan}; do
    b="$work/build-$kind"
    if [[ $kind == tsan ]]; then
        flags=(-DEXTRA="-fsanitize=thread;-g" -DCMAKE_C_COMPILER=clang -DCMAKE_CXX_COMPILER=clang++
               -DOpenMP_C_FLAGS=-fopenmp=libomp -DOpenMP_CXX_FLAGS=-fopenmp=libomp -DOpenMP_C_LIB_NAMES=omp
               -DOpenMP_CXX_LIB_NAMES=omp -DOpenMP_omp_LIBRARY="$(dirname "$archer")/libomp.so")
    else
        flags=(-DEXTRA="-fsanitize=address,undefined;-fno-sanitize-recover=undefined;-fno-omit-frame-pointer;-g"
               -DCMAKE_C_COMPILER=gcc -DCMAKE_CXX_COMPILER=g++)
    fi
    JOBS="$jobs" bash "$here/mini_build.sh" "$source" "$b" -DREADER="$p/vc_reader" -DCMAKE_CXX_FLAGS_RELEASE=-O1 \
        -DCMAKE_C_FLAGS_RELEASE=-O1 "${flags[@]}"
    tool="$b/vc_gen_normalgrids"
    log="$work/$kind.log"; : > "$log"
    echo "== $kind: unit test" | tee -a "$log"
    "${fixed[@]}" "$b/test_normal_grid_generate" >> "$log" 2>&1 || status=1
    "${fixed[@]}" "$b/test_native_thinning" >> "$log" 2>&1 || status=1
    # Real data: 8 slices in one pass, then the same with a budget that forces several passes.
    for budget in 512 8; do
        rm -rf "$work/san_out"
        echo "== $kind: XY layer 50, 8 slices, budget $budget MiB" | tee -a "$log"
        OMP_NUM_THREADS=$threads "${fixed[@]}" "$tool" generate -i "$volume" -o "$work/san_out" --direction xy \
            --num-parts 102 --part-id 50 --sparse-volume 24 --prune-min-length-px 20 --preview-every 4 \
            --chunk-budget-mib "$budget" >> "$log" 2>&1 || status=1
        echo "grids: $(find "$work/san_out" -name '*.grid' -size +0 | wc -l)" | tee -a "$log"
        rm -rf "$work/san_out"
    done
    echo "== $kind: small crop, all three directions, budget 1 MiB" | tee -a "$log"
    OMP_NUM_THREADS=$threads "${fixed[@]}" "$tool" generate -i "$work/crop.zarr" -o "$work/san_out" --sparse-volume 24 \
        --prune-min-length-px 20 --preview-every 4 --chunk-budget-mib 1 >> "$log" 2>&1 || status=1
    echo "grids: $(find "$work/san_out" -name '*.grid' -size +0 | wc -l)" | tee -a "$log"
    rm -rf "$work/san_out"
    echo "$kind reports: $(grep -cE 'WARNING: ThreadSanitizer|ERROR: (Address|Leak)Sanitizer|runtime error:' "$log" || true) (log: $log)"
done
(( status == 0 )) && echo "SANITIZERS CLEAN" || { echo "SANITIZERS FOUND SOMETHING, or a run failed: see the logs" >&2; exit 1; }
