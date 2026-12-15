#!/bin/bash
# KIC 10284655 follow-up: pixel difference image of the single event (plus Kepler-7 b as an on-target
# check) and a search of TESS full-frame images for another transit.
set -u
python3 tools/analysis/diff_image.py 10284655 55990.74 15 --out "$OUT" --cache /tmp/c || echo "10284655 diff failed"
# Kepler-7 b: P 4.8855 d, epoch BJD 2454967.277 (MJD 54966.777); a transit in Q2
python3 tools/analysis/diff_image.py 5780885 $(python3 -c "print(round(54966.777+4.8855*13, 4))") 5.2 --out "$OUT" --cache /tmp/c || echo "Kepler-7 diff failed"
python3 tools/analysis/tess_single.py 10284655 1050 15 --out "$OUT" --cache /tmp/c || echo "TESS search failed"
