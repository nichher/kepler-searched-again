#!/bin/bash
# TRICERATOPS FPP of KIC 7287677 on the Oracle runner (ORACLE_SCRIPT), same as scripts/analysis/fpp_7287677.sh on
# analysis-run, in its own venv (runner tool cache, kr-fpp-venv) so the vetter's venv keeps its versions.
# Results are printed to the log ("FPP_JSON ..." lines), since artifacts cannot be downloaded by the reader.
set -o pipefail
V=$RUNNER_TOOL_CACHE/kr-fpp-venv
python3 --version
"$V/bin/python" -c 'import triceratops' 2>/dev/null || {
  rm -rf "$V"; python3 -m venv "$V" || exit 1
  "$V/bin/python" -m pip install --quiet --upgrade pip
  "$V/bin/python" -m pip install --quiet --only-binary=tables,blosc2,numpy,scipy,pandas,numba,llvmlite,astropy,matplotlib \
    --prefer-binary "numpy<2" "scipy<1.14" "pandas<2.3" "setuptools<81" "tables==3.9.2" matplotlib astropy \
    astroquery mechanicalsoup emcee seaborn numba pyrr lightkurve arviz corner beautifulsoup4 xarray semantic-version 2>&1 | tail -5
  "$V/bin/python" -m pip install --quiet --prefer-binary celerite 2>&1 | tail -3
  "$V/bin/python" -m pip install --quiet --no-deps triceratops==1.1.0 pytransit==2.2 2>&1 | tail -3; }
"$V/bin/python" -c "import triceratops.triceratops, lightkurve; print('triceratops ok')" || exit 1
nproc
nice -n 5 "$V/bin/python" tools/analysis/fpp_triceratops.py --out "$OUT" ${FPP_ARGS:-}
for f in "$OUT"/fpp_result.json; do [ -f "$f" ] && echo "FPP_JSON $(tr -d '\n' < "$f")"; done
for f in "$OUT"/stars_A.csv "$OUT"/probs_*.csv; do [ -f "$f" ] && { echo "== $(basename "$f")"; head -30 "$f"; }; done
exit 0
