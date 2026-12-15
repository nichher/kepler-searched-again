#!/bin/bash
# v2.2 new passes that look like box dips around planet hosts: stacked difference images and null epochs.
# 7287677: 24.25 d (host K04815.01 at 18.37 d); 7047824: 8.47 d (host K02806.01 at 24.75 d); 5631257: 5.03 d.
set -u
while read k P E D; do
  python3 tools/analysis/diff_image_periodic.py $k $P $E $D --out "$OUT" --cache /tmp/c || echo "pdiff $k failed"
  python3 scripts/analysis/vet_null.py $k $P $E $D > "$OUT/${k}_null.txt" 2>&1 || echo "null $k failed"
  cat "$OUT/${k}_null.txt"
done <<'L'
7287677 24.24789803 54982.027882 4.5
7047824 8.46619268 54967.760508 1.5
5631257 5.02693458 54965.548689 2.5
L
