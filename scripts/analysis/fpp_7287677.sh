#!/bin/bash
# TRICERATOPS false-positive probability of KIC 7287677 24.25 d (tools/analysis/fpp_triceratops.py). Free runner.
set -o pipefail
python3 -m pip install --quiet "numpy<2" "scipy<1.14" triceratops lightkurve 2>&1 | tail -5
python3 -c "import triceratops, lightkurve; print('triceratops', getattr(triceratops,'__version__','?'), 'lightkurve', lightkurve.__version__)"
python3 tools/analysis/fpp_triceratops.py --out "$OUT" ${FPP_ARGS:-}
