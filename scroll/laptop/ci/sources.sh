#!/usr/bin/env bash
# villa at the base commit, one folder per version, only the parts we compile.
#   ./sources.sh WORKDIR VERSION...    old | new (commits 1+2) | fast (commits 1+2+3) | blosc (only patch 4)
set -euo pipefail
laptop="$(cd "$(dirname "$0")/.." && pwd)"; work="$1"; shift
commit=54e1f07ad8097953035351f4b1db834ee1d59c99
for v in "$@"; do
    [[ -d "$work/$v" ]] && continue
    git init -q "$work/$v"; git -C "$work/$v" remote add origin https://github.com/ScrollPrize/villa.git
    git -C "$work/$v" fetch -q --depth 1 --filter=blob:none origin "$commit"
    git -C "$work/$v" sparse-checkout set volume-cartographer vc_reader vc_object_store
    git -C "$work/$v" checkout -q FETCH_HEAD
    if [[ $v == blosc ]]; then git -C "$work/$v" apply "$laptop/0004-blosc-byte-shuffle.diff"; continue; fi
    [[ $v == old ]] || git -C "$work/$v" apply "$laptop/0001-decode-once.diff" "$laptop/0002-thin-occupied-part.diff"
    [[ $v != fast ]] || git -C "$work/$v" apply "$laptop/0003-faster-thinning.diff"
done
