#!/bin/bash
# KIC 12166755 at its vetted ephemeris (P 22.91204228 d, epoch MJD 54970.907567, 2.5 h): stacked pixel
# difference image, light-curve depth with the pixel method's windows, and vet_periodic's null test.
set -u
pip install --quiet pandas
E=54970.907567; P=22.91204228
python3 tools/analysis/diff_image_periodic.py 12166755 $P $E 2.5 --out "$OUT" --cache /tmp/c || echo "pdiff failed"
python3 scripts/analysis/lc_local_depth.py 12166755 $P $E 2.5
python3 scripts/analysis/vet_null.py 12166755 $P $E 2.5
