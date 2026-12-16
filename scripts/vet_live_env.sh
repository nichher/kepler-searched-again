#!/bin/bash
# Python for scripts/vet_live.sh in a GitHub Actions job: a venv in the runner tool cache (kept between jobs on the
# self-hosted runners; the same venv vet-oracle.yml makes), else a user-site install when python3-venv is missing.
# Nothing system-wide. Appends PY=... to $GITHUB_ENV.
set -eu
V=$RUNNER_TOOL_CACHE/kr-vet-venv
python3 --version
# a venv counts only if it imports numpy (a failed "python3 -m venv" leaves a broken one behind)
if "$V/bin/python" -c 'import numpy' 2>/dev/null || { rm -rf "$V"; python3 -m venv "$V" 2>/dev/null; }; then P=$V/bin/python; U=
else echo "no venv module: user-site install"; P=python3; U="--user --break-system-packages"
     python3 -m pip --version || { curl -sSfo /tmp/get-pip.py https://bootstrap.pypa.io/get-pip.py && python3 /tmp/get-pip.py --user --break-system-packages -q; }; fi
# pandas: vet_periodic.py imports it for some rows (without it every row is an error)
$P -c 'import numpy, scipy, pandas, astropy, matplotlib' 2>/dev/null || $P -m pip install --quiet $U numpy scipy pandas astropy matplotlib
$P -c "import numpy, scipy, pandas, astropy, matplotlib; print('deps ok', numpy.__version__)"
echo "PY=$P" >> "$GITHUB_ENV"
