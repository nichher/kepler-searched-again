#!/usr/bin/env bash
# Release builds of vc_gen_normalgrids from one villa commit: old = unchanged,
# new = commits 1 and 2 (decode once), fast = new + commit 3 (faster thinning).
#   ./build.sh [WORKDIR]      WORKDIR defaults to ~/ng_bench
# JOBS=4 limits heat. Names missing packages and stops; INSTALL=1 as root installs them.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
work="${1:-$HOME/ng_bench}"
jobs="${JOBS:-4}"
commit=54e1f07ad8097953035351f4b1db834ee1d59c99
packages=(build-essential cmake git ninja-build pkg-config qt6-base-dev libboost-program-options-dev
    libceres-dev libsuitesparse-dev libopencv-dev libopencv-contrib-dev libblosc-dev libblosc2-dev
    libzstd-dev libcurl4-openssl-dev libconcurrentqueue-dev nlohmann-json3-dev libavahi-client-dev
    libsqlite3-dev libssl-dev liblz4-dev libtiff-dev libpng-dev libjpeg-dev zlib1g-dev
    libopenblas-dev liblapack-dev liblapacke-dev libomp-dev gfortran python3)
missing=()
for p in "${packages[@]}"; do
    dpkg-query -W -f='${Status}' "$p" 2>/dev/null | grep -q 'install ok installed' || missing+=("$p")
done
if (( ${#missing[@]} )) && [[ "${INSTALL:-0}" == 1 && $EUID == 0 ]]; then
    apt-get update -q && DEBIAN_FRONTEND=noninteractive apt-get install -y -q --no-install-recommends "${missing[@]}"
    missing=()
fi
unset INSTALL   # autoconf (libbacktrace inside villa) would take it for the install program
if (( ${#missing[@]} )); then
    echo "Missing packages. Run this once, then start again:" >&2
    echo "  sudo apt-get update && sudo apt-get install -y --no-install-recommends ${missing[*]}" >&2
    exit 1
fi
mkdir -p "$work"
if [[ ! -d "$work/villa/.git" ]]; then
    git init -q "$work/villa"
    git -C "$work/villa" remote add origin https://github.com/ScrollPrize/villa.git
fi
cd "$work/villa"
git cat-file -e "$commit^{commit}" 2>/dev/null || git fetch -q --depth 1 --filter=blob:none origin "$commit"
for v in old new fast; do
    if [[ ! -d "$work/$v" ]]; then
        git worktree add --detach --no-checkout "$work/$v" "$commit"
        # Only the folders the C++ build reads.
        git -C "$work/$v" sparse-checkout set volume-cartographer vc_reader vc_object_store \
            vesuvius/src/vc3d_fiber_format spiral-fitting
        git -C "$work/$v" checkout --detach "$commit"
    fi
done
for v in new fast; do
    git -C "$work/$v" checkout -- .
    git -C "$work/$v" apply --whitespace=error-all "$here/0001-decode-once.diff"
    git -C "$work/$v" apply --whitespace=error-all "$here/0002-thin-occupied-part.diff"
done
git -C "$work/fast" apply "$here/0003-faster-thinning.diff"
for v in old new fast; do
    cmake -S "$work/$v/volume-cartographer" -B "$work/build-$v" -G Ninja \
        -DCMAKE_BUILD_TYPE=Release -DCMAKE_C_COMPILER=gcc -DCMAKE_CXX_COMPILER=g++ \
        -DBLA_VENDOR=OpenBLAS -DVC_BUILD_APPS=ON -DVC_BUILD_FLATBOI=OFF -DVC_BUILD_PYTHON=OFF \
        -DVC_TESTING=ON -DVC_READER_ENABLE_CUDA=OFF
    nice cmake --build "$work/build-$v" --parallel "$jobs" --target vc_gen_normalgrids
done
# No match, or a failed download of the test chunk, must not pass as success.
for v in new fast; do
    nice cmake --build "$work/build-$v" --parallel "$jobs" --target \
        test_normal_grid_generate test_normalgridtools test_gridstore test_remote_grid_file
    VC_TEST_REQUIRE_NETWORK=1 ctest --test-dir "$work/build-$v" --no-tests=error --output-on-failure \
        -R '^(test_normal_grid_generate|test_normalgridtools|test_gridstore|test_remote_grid_file|test_normal_grid_threshold_resume)$'
done
# The reader's own thinning test, on the changed thinning.
cmake -S "$work/fast/vc_reader" -B "$work/build-reader-test" -G Ninja -DCMAKE_BUILD_TYPE=Release \
    -DVC_READER_BUILD_PYTHON=OFF -DVC_READER_BUILD_NATIVE_TESTS=ON -DVC_READER_ENABLE_CUDA=OFF
nice cmake --build "$work/build-reader-test" --parallel "$jobs" --target test_native_thinning
ctest --test-dir "$work/build-reader-test" --no-tests=error --output-on-failure -R '^test_native_thinning$'
echo "BUILD OK"
find "$work/build-old" "$work/build-new" "$work/build-fast" -type f -name vc_gen_normalgrids
