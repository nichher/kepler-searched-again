#!/bin/bash
# VM side of scripts/vultr_cmb.sh (bench): on a fresh Vultr GPU VM (Ubuntu 24.04, root) make the environment the
# Vast combined pass gets from the nvidia/cuda:12.6.3-devel-ubuntu24.04 image (NVIDIA driver, CUDA 12.6 nvcc +
# cudart), then run the SAME runner as on Vast: scripts/pilot_pod_run.sh stars.txt c combined STOP_NEW (Octave,
# NASA code, mex/CUDA builds with -arch=native for this GPU, bit-exact unit gate, then the stars; pod.env settings).
# Markers: /root/kr_phase (setup|driver|cuda|run|done ...). Usage: vultr_cmb_vm.sh STOP_NEW_EPOCH
set -uo pipefail
STOP_NEW=${1:?stop time}
phase() { echo "$*" > /root/kr_phase; echo "== $(date -u +%T) $*"; }
trap 'rc=$?; case "$(cat /root/kr_phase 2>/dev/null)" in done*) ;; *) echo "done exit-$rc" > /root/kr_phase;; esac' EXIT
export DEBIAN_FRONTEND=noninteractive
phase setup
cd /root/kepler && tar xzf /root/src.tgz || { phase "done untar-failed"; exit 1; }
# a fresh Ubuntu VM runs cloud-init and unattended-upgrades at boot: wait for them, so apt is free
timeout 600 cloud-init status --wait > /dev/null 2>&1 || true
systemctl stop unattended-upgrades apt-daily.service apt-daily-upgrade.service 2>/dev/null || true
for i in $(seq 1 60); do fuser /var/lib/dpkg/lock-frontend /var/lib/apt/lists/lock > /dev/null 2>&1 || break; sleep 5; done
for a in 1 2 3 4; do apt-get update -q > /root/apt.log 2>&1 && break; sleep $((15 * a)); done
# a failed install is tried again (run 51267179288 lost its stage to one failure 7 s into setup)
for a in 1 2 3 4 5; do
  apt-get -o DPkg::Lock::Timeout=300 install -y -q --no-install-recommends build-essential pciutils wget ca-certificates >> /root/apt.log 2>&1 && break
  tail -5 /root/apt.log
  [ $a = 5 ] && { phase "done apt-failed"; exit 1; }
  sleep $((20 * a)); dpkg --configure -a >> /root/apt.log 2>&1; apt-get update -q >> /root/apt.log 2>&1
done
lspci | grep -i nvidia
if ! nvidia-smi > /dev/null 2>&1; then
  phase driver
  apt-get install -y -q nvidia-driver-570-server nvidia-utils-570-server >> /root/apt.log 2>&1 \
    || apt-get install -y -q nvidia-driver-550-server nvidia-utils-550-server >> /root/apt.log 2>&1 \
    || { phase "done driver-install-failed"; tail -20 /root/apt.log; exit 1; }
  modprobe nvidia 2>> /root/apt.log || true
  nvidia-smi > /dev/null 2>&1 || { phase "done driver-not-loaded"; tail -20 /root/apt.log; exit 1; }
  echo "driver: installed nvidia-driver-5xx-server"
else echo "driver: preinstalled"; fi
nvidia-smi
nvidia-smi -q | grep -iE 'product name|driver version|cuda version|virtualization mode|vgpu' | sort -u
phase cuda
if ! command -v nvcc > /dev/null && [ ! -x /usr/local/cuda/bin/nvcc ]; then
  wget -q https://developer.download.nvidia.com/compute/cuda/repos/ubuntu2404/x86_64/cuda-keyring_1.1-1_all.deb -O /root/ck.deb \
    && dpkg -i /root/ck.deb >> /root/apt.log 2>&1 && apt-get update -q >> /root/apt.log 2>&1 \
    && apt-get install -y -q --no-install-recommends cuda-nvcc-12-6 cuda-cudart-dev-12-6 >> /root/apt.log 2>&1 \
    || { phase "done cuda-install-failed"; tail -20 /root/apt.log; exit 1; }
  [ -e /usr/local/cuda ] || ln -s /usr/local/cuda-12.6 /usr/local/cuda
fi
export PATH=/usr/local/cuda/bin:$PATH LD_LIBRARY_PATH=/usr/local/cuda/lib64:${LD_LIBRARY_PATH:-}
nvcc --version | tail -1
phase run
bash scripts/pilot_pod_run.sh stars.txt c combined "$STOP_NEW" 0 > /root/run.log 2>&1
rc=$?
phase "done exit-$rc"
