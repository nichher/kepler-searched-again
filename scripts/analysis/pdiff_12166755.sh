#!/bin/bash
# Stacked difference images with transit-block bootstrap errors: KIC 12166755 and Kepler-7 b.
set -u
python3 tools/analysis/diff_image_periodic.py 12166755 22.91204228 54970.907567 2.5 --out "$OUT" --cache /tmp/c || echo "pdiff failed"
python3 tools/analysis/diff_image_periodic.py 5780885 4.885488596 54966.777 5.16 --out "$OUT" --cache /tmp/c || echo "Kepler-7 pdiff failed"
