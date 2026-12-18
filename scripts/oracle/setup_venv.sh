#!/bin/bash
# Build (or reuse) the hash-pinned venv for the CPU shard jobs.  usage: setup_venv.sh VENV_DIR   (prints PY=<python> last)
# No network bootstrap scripts: pip comes from the distro (python3-venv/ensurepip, or python3-pip), every Python
# package is installed with --require-hashes from scripts/oracle/requirements-*.txt.
set -euo pipefail
V=${1:?venv dir}
here=$(cd "$(dirname "$0")" && pwd)
req=$here/requirements-cpu.txt
stamp=$(sha256sum "$req" | cut -d' ' -f1)-$(python3 -c 'import sys;print("%d.%d"%sys.version_info[:2])')
python3 --version
# A cached venv on the persistent runner is reused only if (a) the stamp matches and (b) EVERY installed file still
# matches its wheel RECORD hash and no unrecorded .py/.pth/.so exists (verify_venv.py, run by the SYSTEM python3 so no
# venv code executes before it is trusted). Costs ~2 s vs ~30 s for a rebuild; any mismatch rebuilds from scratch.
if [ -x "$V/bin/python" ] && [ "$(cat "$V/.reqs.stamp" 2>/dev/null)" = "$stamp" ] \
   && python3 -I "$here/verify_venv.py" "$V"; then
  echo "venv $V up to date and verified (stamp $stamp)"
else
  echo "venv $V missing, stale or failed verification: rebuilding"
  rm -rf "$V"
  if python3 -m venv "$V" 2>/dev/null; then
    "$V/bin/python" -m pip install --quiet --require-hashes --only-binary :all: -r "$req"
  elif python3 -m venv --without-pip "$V" 2>/dev/null && python3 -m pip --version >/dev/null 2>&1; then
    # python3-venv's ensurepip is missing: build a pip-less venv and install into it with the distro's pip
    echo "no ensurepip: pip-less venv + system pip --python"
    python3 -m pip --python "$V/bin/python" install --quiet --require-hashes --only-binary :all: -r "$req"
  else
    # last resort: hash-pinned virtualenv from the distro's pip (no curl|python bootstrap)
    python3 -m pip --version >/dev/null 2>&1 || { echo "::error::need python3-venv or python3-pip from the OS package manager on this runner"; exit 1; }
    echo "no venv module: hash-pinned virtualenv"
    rm -rf "$V"
    python3 -m pip install --quiet --user --break-system-packages --require-hashes --only-binary :all: -r "$here/requirements-bootstrap.txt"
    python3 -m virtualenv -q "$V"
    "$V/bin/python" -m pip install --quiet --require-hashes --only-binary :all: -r "$req"
  fi
  echo "$stamp" > "$V/.reqs.stamp"
fi
P=$V/bin/python
$P -I -c "import numpy, scipy, astropy, wotan; print('deps ok under -I', numpy.__version__)"
echo "PY=$P"
