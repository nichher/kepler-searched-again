#!/bin/bash
# TRICERATOPS FPP of KIC 7287677 on the Oracle runner (ORACLE_SCRIPT), same as scripts/analysis/fpp_7287677.sh on
# analysis-run, in its own venv (runner tool cache, kr-fpp-venv) so the vetter's venv keeps its versions.
# Results are printed to the log ("FPP_JSON ..." lines), since artifacts cannot be downloaded by the reader.
set -o pipefail
# no python3-venv on this VM: packages go to their own --target directory (runner tool cache), put first on
# PYTHONPATH, so the vetter's user-site packages are left as they are
T=$RUNNER_TOOL_CACHE/kr-fpp-site
export PYTHONPATH=$T
python3 --version
python3 -c 'import coverage, triceratops.triceratops; assert int(coverage.__version__.split(".")[0]) >= 7' 2>/dev/null || {
  rm -rf "$T"; mkdir -p "$T"
  PI="python3 -m pip install --quiet --target $T --break-system-packages"
  $PI --only-binary=tables,blosc2,numpy,scipy,pandas,numba,llvmlite,astropy,matplotlib \
    --prefer-binary "numpy<2" "scipy<1.14" "pandas<2.3" "setuptools<81" "tables==3.9.2" matplotlib astropy \
    astroquery mechanicalsoup emcee seaborn numba pyrr lightkurve arviz corner beautifulsoup4 xarray semantic-version 2>&1 | tail -5
  $PI --prefer-binary celerite "coverage>=7.4" 2>&1 | tail -3   # numba fails on the system's old coverage package
  $PI --no-deps triceratops==1.1.0 pytransit==2.2 2>&1 | tail -3; }
python3 -c "import numpy, triceratops.triceratops, lightkurve; print('triceratops ok, numpy', numpy.__version__)" || exit 1
nproc
nice -n 5 python3 tools/analysis/fpp_triceratops.py --out "$OUT" ${FPP_ARGS:-}
for f in "$OUT"/fpp_result.json; do [ -f "$f" ] && echo "FPP_JSON $(tr -d '\n' < "$f")"; done
for f in "$OUT"/stars_A.csv "$OUT"/probs_*.csv; do [ -f "$f" ] && { echo "== $(basename "$f")"; head -30 "$f"; }; done
exit 0
