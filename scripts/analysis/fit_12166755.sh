#!/bin/bash
# Limb-darkened transit fit of KIC 12166755 (DR25: Teff 4842 K, logg 4.51; Kepler-band quadratic LD ~0.55, 0.15),
# plus Kepler-7 b as a known planet to check the method.
set -u
pip install --quiet pandas batman-package
python3 scripts/analysis/fit_transit.py 12166755 22.91204228 54970.907567 2.5 --rho 2.04 || echo "fit 12166755 failed"
python3 scripts/analysis/fit_transit.py 5780885 4.885488596 54966.777 5.16 --u1 0.40 --u2 0.26 --rho 0.25 || echo "fit kepler-7 failed"
