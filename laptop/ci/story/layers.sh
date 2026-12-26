#!/usr/bin/env bash
# layers.sh old|new XY XZ YZ [LAYERS...]   whole grids of single chunk layers: "A-B" of COUNT per direction, as A-B/COUNT
# Program folders tools/old and tools/new, volume v.zarr, output g_old or g_new, all in the working folder.
set -euo pipefail
v="$1"; shift; export LD_LIBRARY_PATH="$PWD/tools/$v"
for spec in "$@"; do                       # xy:20-31/99
    d="${spec%%:*}"; r="${spec#*:}"; n="${r#*/}"; r="${r%/*}"
    for i in $(seq "${r%-*}" "${r#*-}"); do
        s=$(date +%s.%N)
        "tools/$v/vc_gen_normalgrids" generate -i v.zarr -o "g_$v" --direction "$d" --num-parts "$n" --part-id "$i" --prune-min-length-px 20 --chunk-budget-mib 2000 > "log_$v" 2>&1 || { tail "log_$v"; exit 1; }
        rm -rf "g_$v/${d}_img"
        echo "$v $d $i/$n $(awk "BEGIN{printf \"%.1f\", $(date +%s.%N) - $s}") s" | tee -a "result/times_$v.txt"
    done
done
( cd "g_$v" && find . -name '*.grid' -print0 | sort -z | xargs -0 sha256sum ) > "result/sha_$v.txt"
# The tool writes metadata.json only for a complete run, and the tracer wants it: the settings used above.
[ -f "g_$v/metadata.json" ] || echo '{"chunk-budget-mib": 2000, "debug-per-slice": false, "grid-step": 64, "input-level": 0, "io-threads": 0, "preview-every": 100, "prune-min-length-px": 20.0, "sparse-volume": 1, "spiral-step": 20.0, "verify-grid-save": false}' > "g_$v/metadata.json"
