#!/usr/bin/env bash
# build.sh NAME   villa at the base commit + tracer/variants/NAME/*.diff, cmake options in variants/NAME/cmake -> tools/NAME
set -euo pipefail
n="$1"; H="$(cd "$(dirname "$0")" && pwd)"; cd "$RUNNER_TEMP"; export CCACHE_DIR="$RUNNER_TEMP/ccache" CCACHE_MAXSIZE=900M CCACHE_NOHASHDIR=1
git init -q villa; cd villa; git remote add origin https://github.com/ScrollPrize/villa.git
git fetch -q --depth 1 --filter=blob:none origin 54e1f07ad8097953035351f4b1db834ee1d59c99
git sparse-checkout set volume-cartographer vc_reader vc_object_store vesuvius/src/vc3d_fiber_format spiral-fitting; git checkout -q FETCH_HEAD
for d in "$H/variants/$n"/*.diff; do [ -e "$d" ] && git apply --whitespace=nowarn "$d"; done; cd ..
target=vc_grow_seg_from_seed; opts=(); [ -f "$H/variants/$n/target" ] && target="$(cat "$H/variants/$n/target")"; [ -f "$H/variants/$n/cmake" ] && mapfile -t opts < "$H/variants/$n/cmake"
[ -f "$H/variants/$n/pre.sh" ] && source "$H/variants/$n/pre.sh"
cmake -S villa/volume-cartographer -B build -G Ninja -DCMAKE_BUILD_TYPE=Release -DBLA_VENDOR=OpenBLAS -DVC_BUILD_APPS=ON -DVC_BUILD_FLATBOI=OFF -DVC_BUILD_PYTHON=OFF \
  -DVC_TESTING=OFF -DVC_READER_ENABLE_CUDA=OFF -DCMAKE_C_COMPILER_LAUNCHER=ccache -DCMAKE_CXX_COMPILER_LAUNCHER=ccache "${opts[@]}"
time cmake --build build --parallel 4 --target $target
[ -f "$H/variants/$n/post.sh" ] && source "$H/variants/$n/post.sh"
mkdir -p "tools/$n"; for p in $target; do cp "build/bin/$p" "tools/$n/"; done
for p in $target; do ldd "build/bin/$p"; done | awk -v b="$RUNNER_TEMP/" 'index($3, b) == 1 {print $3}' | sort -u | xargs -I{} cp -L {} "tools/$n/"
find "tools/$n" -type f -exec strip --strip-debug {} +
ccache -s | head -8; ls -la "tools/$n"; tar -czf "tools-$n.tar.gz" tools
