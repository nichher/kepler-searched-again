#!/bin/bash
# Difference images: KIC 10284655's single event, plus Kepler-7 b (KIC 5780885, on-target planet check).
set -u
python3 tools/analysis/diff_image.py 10284655 55990.74 15 --out "$OUT" --cache /tmp/c || echo "10284655 failed"
# Kepler-7 b: P 4.8855 d, epoch BJD 2454967.276 (MJD 54966.776); pick a transit in Q2 (MJD ~55030)
python3 tools/analysis/diff_image.py 5780885 $(python3 -c "print(54966.776+4.8855*13)") 5.2 --out "$OUT" --cache /tmp/c || echo "Kepler-7 failed"
