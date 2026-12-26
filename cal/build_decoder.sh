#!/usr/bin/env bash
# as root: build_decoder.sh DIR LOG. Clone ONE pinned commit (network), then compile as user vcdec WITHOUT network and without privileges.
set -euo pipefail
COMMIT=81f651964a93c059561775adb4178ba8a2a48248; D=$1; here="$(cd "$(dirname "$0")" && pwd)"
id vcdec >/dev/null 2>&1 || useradd --system --no-create-home --shell /usr/sbin/nologin vcdec
mkdir -p "$D/src" "$D/out"; cd "$D/src"; [ -d .git ] || git init -q
git fetch -q --depth 1 https://github.com/SuperOptimizer/volume-compressor.git "$COMMIT"; git checkout -q FETCH_HEAD; [ "$(git rev-parse HEAD)" = "$COMMIT" ]
echo "commit $(git rev-parse HEAD)"; sha256sum volcomp.h; ls LICENSE* 2>/dev/null; grep -c . volcomp.h
# only this header is used. Stop if it can do more than arithmetic on memory.
if grep -nE '\b(system|popen|execv[pe]*|execl[pe]*|fork|socket|connect|dlopen|getenv|fopen|open|unlink|remove|mmap|syscall|ptrace)[[:space:]]*\(' volcomp.h | grep -vE '^[0-9]+:[[:space:]]*(\*|//)'; then echo "STOP: unexpected calls in the header"; exit 3; fi
grep -nE '^[[:space:]]*#[[:space:]]*include' volcomp.h
mkdir -p "$D/b"; cp volcomp.h "$here/vdec.c" "$D/b/"; chown -R vcdec "$D/b" "$D/out"; chmod 755 "$D" "$D/b"
unshare -n setpriv --reuid=vcdec --regid=vcdec --clear-groups --no-new-privs --bounding-set=-all env -i PATH=/usr/bin:/bin bash -c "cd '$D/b' && gcc -O2 -march=native -std=gnu11 -shared -fPIC -Werror=incompatible-pointer-types -Werror=implicit-function-declaration vdec.c -o vdec.so -lm"
chown root "$D/b/vdec.so"; chmod 755 "$D/b/vdec.so"; echo "built: $(sha256sum "$D/b/vdec.so")"
