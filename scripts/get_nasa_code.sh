#!/usr/bin/env bash
# Fetch only the parts of NASA's Kepler pipeline this project uses (TPS + common MATLAB),
# as a sparse, blobless clone. Usage: scripts/get_nasa_code.sh [dest]  (default: third_party/kepler-pipeline)
set -euo pipefail
dest="${1:-third_party/kepler-pipeline}"
if [ -d "$dest/.git" ]; then echo "already present: $dest"; exit 0; fi
git clone --filter=blob:none --sparse https://github.com/nasa/kepler-pipeline.git "$dest"
git -C "$dest" sparse-checkout set source-code/matlab/tps source-code/matlab/common parameters/tps_dv
echo "NASA code in $dest (set KEPLER_PIPELINE=$dest)"
