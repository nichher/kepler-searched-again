#!/bin/bash
# Speed of the wotan CUDA port only (steps 1-2 of gpu_bench.sh).
set -x
export DEBIAN_FRONTEND=noninteractive PATH=/usr/local/cuda/bin:$PATH
apt-get update -q >/dev/null && apt-get install -yq python3-venv python3-dev make >/dev/null
nvidia-smi --query-gpu=name --format=csv,noheader; nproc
python3 -m venv /opt/v && /opt/v/bin/pip install -q wotan==2.1.2
timeout 300 make -f Makefile.wt lib cudalib; echo "build exit $?"
timeout 600 /opt/v/bin/python tools/followup/wt_batch_bench.py 200; echo "batch200 exit $?"
timeout 900 /opt/v/bin/python tools/followup/wt_batch_bench.py 2000; echo "batch2000 exit $?"
