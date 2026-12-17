#!/bin/bash
# GPU profiling on a rented machine (run by scripts/vast_gpu_test.sh via TEST_SCRIPT). Every step has a time limit,
# so one hung step cannot eat the machine's whole budget. Prints everything.
set -x
export DEBIAN_FRONTEND=noninteractive PATH=/usr/local/cuda/bin:$PATH
apt-get update -q >/dev/null && apt-get install -yq python3-venv python3-dev git make >/dev/null
nvidia-smi --query-gpu=name,driver_version --format=csv,noheader; nproc
python3 -m venv /opt/v && /opt/v/bin/pip install -q setuptools transitleastsquares==2.3.0 "numba-cuda[cu12]" wotan==2.1.2 batman-package
echo "=== step 1: build the wotan port (C + CUDA)"
timeout 300 make -f Makefile.wt lib tool cuda cudalib PYTHON=/opt/v/bin/python; echo "build exit $?"
echo "=== step 2: CUDA vs C vs wotan, batch speed"
timeout 600 /opt/v/bin/python tools/followup/wt_batch_bench.py 200; echo "batch200 exit $?"
timeout 900 /opt/v/bin/python tools/followup/wt_batch_bench.py 2000; echo "batch2000 exit $?"
echo "=== step 3: golden test incl. CUDA tool"
timeout 900 /opt/v/bin/python tests/golden/wt_golden.py; echo "wt_golden exit $?"
echo "=== step 4: TLS 2.3 events-gpu on the GPU"
/opt/v/bin/python -c 'from transitleastsquares import gpu; print("tls gpu available:", gpu.available())'
timeout 1500 /opt/v/bin/python tools/followup/tls_bench.py --out /root/gpu4y.csv --stars 4 --years 4 --threads "$(nproc)" --backends events-gpu; echo "tls exit $?"
cat /root/gpu4y.csv
