#!/usr/bin/env bash
# threads.sh PROGRAM SEED GENERATIONS   1, 2, 4 threads in one process; 1, 2, 4 processes with one thread
set -uo pipefail; n=$1; i=$2; g=$3; H="$GITHUB_WORKSPACE/tracer"; mkdir -p out
for t in 1 2 4; do python3 $H/run.py d $UM out/t$t 1 $t 1 $i,$i $g $n | tail -1; done
for p in 2 4; do python3 $H/run.py d $UM out/p$p 1 1 $p $(python3 -c "print(','.join(['$i']*$p))") $g $n@A=1 | tail -1; done
for f in out/*/; do echo "== $f"; cat $f/table.md; done | tee out/table.md
