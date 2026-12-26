#!/usr/bin/env bash
# One released c-blosc2, built from source, on the given chunks.   ./codec_source.sh VERSION WORKDIR CHUNK...
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"; v="$1"; work="$2/$1"; shift 2; mkdir -p "$work"
curl -fsSL --retry 5 "https://github.com/Blosc/c-blosc2/archive/refs/tags/v$v.tar.gz" | tar -xz -C "$work" --strip-components 1
cmake -S "$work" -B "$work/b" -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTS=OFF -DBUILD_FUZZERS=OFF -DBUILD_BENCHMARKS=OFF \
    -DBUILD_EXAMPLES=OFF -DBUILD_STATIC=OFF -DCMAKE_INSTALL_PREFIX="$work/i" -DCMAKE_INSTALL_LIBDIR=lib > "$work/log" 2>&1 &&
    cmake --build "$work/b" --parallel "${JOBS:-4}" --target install >> "$work/log" 2>&1 || { tail -20 "$work/log" >&2; exit 1; }
gcc -O2 -I"$work/i/include" "$here/codec.c" -o "$work/codec" -L"$work/i/lib" -lblosc2 -Wl,-rpath,"$work/i/lib"
"$work/codec" "$@"
