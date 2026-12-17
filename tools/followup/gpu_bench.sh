#!/bin/bash
# GPU profiling on a rented machine (run by scripts/vast_gpu_test.sh via TEST_SCRIPT): TLS 2.3 events-gpu vs CPU
# backends on the same synthetic stars, then the wotan C/CUDA port (if present) against wotan. Prints everything.
set -x
export DEBIAN_FRONTEND=noninteractive
apt-get update -q >/dev/null && apt-get install -yq python3-venv python3-dev git >/dev/null
nvidia-smi --query-gpu=name,driver_version --format=csv,noheader; nproc
python3 -m venv /opt/v && /opt/v/bin/pip install -q setuptools transitleastsquares==2.3.0 "numba-cuda[cu12]" wotan==2.1.2 batman-package
/opt/v/bin/python -c 'from transitleastsquares import gpu; print("tls gpu available:", gpu.available())'
NT=$(nproc)
/opt/v/bin/python tools/followup/tls_bench.py --out /root/gpu4y.csv --stars 4 --years 4 --threads "$NT" --backends events-gpu,events,fused-pl
cat /root/gpu4y.csv
if [ -f Makefile.wt ]; then
  make -f Makefile.wt lib tool cuda && /opt/v/bin/python tests/golden/wt_golden.py; echo "wt_golden exit $?"
  for b in tools/wt_detrend_bench.sh; do [ -f "$b" ] && bash "$b"; done
fi
