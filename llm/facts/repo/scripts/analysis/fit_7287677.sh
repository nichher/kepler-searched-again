#!/bin/bash
# Limb-darkened transit fit of the 24.25 d signal on KIC 7287677 (DR25: Teff 5937 K, logg 4.56, 2.235 g/cc;
# Kepler-band quadratic LD ~0.40, 0.26) and of its known KOI K04815.01 (18.372 d) for comparison.
set -u
pip install --quiet pandas batman-package
python3 scripts/analysis/fit_transit.py 7287677 24.24789803 54982.027882 4.5 --u1 0.40 --u2 0.26 --rho 2.235 || echo "fit 24.25 d failed"
mkdir -p "$OUT/koi" && OUT="$OUT/koi" python3 scripts/analysis/fit_transit.py 7287677 18.3721835 54981.9627 3.738 --u1 0.40 --u2 0.26 --rho 2.235 || echo "fit K04815.01 failed"
