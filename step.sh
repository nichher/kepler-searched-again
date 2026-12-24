#!/bin/bash
# user-space install of AMD's official wheels; no root
V=10.1.0; D=$HOME/rocm-test; IDX=https://stable.repo.amd.com/rocm/whl-next/
free -g | sed -n 2p; df -h $HOME | tail -1; which gcc g++ make python3; python3 --version; ls /usr/lib/wsl/lib | tr '\n' ' '; echo
ldconfig -p | grep -E 'libatomic|libquadmath|libgomp|libfftw3|libnuma|libelf|libdrm' | awk '{print $1}' | sort -u | tr '\n' ' '; echo
ls /usr/include/fftw3.h 2>&1 | tail -1
[ -x $D/bin/python ] || python3 -m venv $D || { echo "venv failed"; exit 1; }
t=$(date +%s); $D/bin/pip install -q --no-cache-dir --index-url $IDX rocm==$V rocm-sdk-device-gfx1153==$V 2>&1 | tail -5
echo "install $(( $(date +%s)-t )) s"; $D/bin/pip list 2>/dev/null | grep -i rocm; du -sh $D | cut -f1
ls $D/bin | tr '\n' ' '; echo
R=$(ls -d $D/lib/python3*/site-packages/_rocm_sdk_core | head -1); ls $R $R/lib | head -90 | tr '\n' ' '; echo
find $R -name 'hip_runtime.h' -o -name 'hipcc' -o -name 'clang++' -o -name 'rocminfo' -o -name 'librocdxg*' -o -name 'ocml*.bc' | sed "s#$D/##"
echo "== rocminfo"; timeout 60 $R/bin/rocminfo 2>&1 | grep -vE 'Uuid' | grep -E 'WSL|Agent|Name:|Compute Unit|Size:|rror|ailed|open' | head -50; echo "exit ${PIPESTATUS[0]}"
