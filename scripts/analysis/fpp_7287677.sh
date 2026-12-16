#!/bin/bash
# TRICERATOPS false-positive probability of KIC 7287677 24.25 d (tools/analysis/fpp_triceratops.py).
# Python 3.12 runner: pip's resolver otherwise falls back to old source tarballs (scipy 1.11, tables 3.8), so the
# heavy packages are pinned to versions with wheels and triceratops/pytransit go in without their own pins.
set -o pipefail
python3 -m pip install --quiet --only-binary=tables,blosc2,numpy,scipy,pandas,numba,llvmlite,astropy,matplotlib \
  --prefer-binary "numpy<2" "scipy<1.14" "pandas<2.3" "setuptools<81" "tables==3.9.2" matplotlib astropy \
  astroquery mechanicalsoup emcee seaborn numba pyrr lightkurve arviz corner beautifulsoup4 xarray semantic-version \
  2>&1 | tail -5
python3 -m pip install --quiet --prefer-binary celerite 2>&1 | tail -3
python3 -m pip install --quiet --no-deps triceratops==1.1.0 pytransit==2.2 2>&1 | tail -3
python3 -c "import triceratops.triceratops, lightkurve, celerite; print('triceratops ok, lightkurve', lightkurve.__version__)" || exit 1
python3 tools/analysis/fpp_triceratops.py --out "$OUT" ${FPP_ARGS:-}
