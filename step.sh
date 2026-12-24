#!/bin/bash
# user-space install of AMD's official tarball; no root
V=10.1.0; D=$HOME/rocm-test; F=therock-dist-linux-gfx1153-$V.tar.gz
rm -rf $D; mkdir -p $D/install; cd $D
t=$(date +%s); curl -fsS --retry 3 -o $F https://stable.repo.amd.com/rocm/core/tarball/$F || exit 1
echo "download $(( $(date +%s)-t )) s, $(stat -c %s $F) bytes, sha256 $(sha256sum $F | cut -c1-64)"
tar -xf $F -C install && rm -f $F; echo "size on disk $(du -sh $D | cut -f1)"
export ROCM_PATH=$D/install; export PATH=$ROCM_PATH/bin:$PATH LD_LIBRARY_PATH=$ROCM_PATH/lib
ls install | tr '\n' ' '; echo; find install -name 'librocdxg*' ; ls install/lib | grep -E 'amdhip64|hsa-runtime' | tr '\n' ' '; echo
for x in "" 1; do echo "== rocminfo HSA_ENABLE_DXG_DETECTION='$x'"; [ -n "$x" ] && export HSA_ENABLE_DXG_DETECTION=1
timeout 60 rocminfo > /tmp/rocminfo.$$ 2>&1; echo "exit $?"; grep -v Uuid /tmp/rocminfo.$$ | grep -E 'WSL|Agent|Name:|Compute Unit|Size:|rror|ailed|open' | head -45; rm -f /tmp/rocminfo.$$; done
cd $GITHUB_WORKSPACE; echo "== compile"; timeout 300 hipcc --offload-arch=gfx1153 -O3 -ffp-contract=off vadd.hip -o vadd 2>&1 | tail -20; hipcc --version | head -2
[ -x vadd ] && for i in 1 2 3; do timeout 120 ./vadd; echo "exit $?"; done
rm -f vadd; true
