#!/bin/bash
# KIC 12166755: best box SNR over epoch at trial periods near the rotation (23.2-23.5 d) and in control ranges.
set -u
python3 scripts/analysis/rot_scan.py 12166755 22.91204228 54970.907567 2.5 --mark 23.21 23.50 \
  --ranges 21.5:25.0:0.02 14.0:17.0:0.05 29:33:0.05 --nphase 700 || echo "rot_scan failed"
