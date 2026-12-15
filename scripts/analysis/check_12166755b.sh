#!/bin/bash
# KIC 12166755: the stacked pixel depth (10 +- 55 ppm) disagrees with the light-curve depth (337 ppm).
# Same local depth method on the PDC and SAP light curves, to see which cadences or windows carry the signal.
set -u
python3 scripts/analysis/lc_local_depth.py 12166755 22.91204228 54970.907567 2.5
python3 scripts/analysis/lc_local_depth.py 5780885 4.885488596 54966.777 5.16 | head -4
