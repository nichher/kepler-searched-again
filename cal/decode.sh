#!/usr/bin/env bash
# decode.sh IN_DIR OUT_PREFIX : the decoder runs as vcdec, without network, without privileges, with an empty environment
set -euo pipefail
chmod -R a+rX "$1"; chown vcdec "$(dirname "$2")"
timeout 1500 unshare -n setpriv --reuid=vcdec --regid=vcdec --clear-groups --no-new-privs --bounding-set=-all env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 /opt/v/bin/python -I /opt/find/decode.py "$1" "$2" /srv/vc/b/vdec.so
