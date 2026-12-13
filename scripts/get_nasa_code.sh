#!/usr/bin/env bash
# Fetch only the parts of NASA's Kepler pipeline this project uses (TPS + common MATLAB),
# as a sparse, blobless clone. Usage: scripts/get_nasa_code.sh [dest]  (default: third_party/kepler-pipeline)
set -euo pipefail
dest="${1:-third_party/kepler-pipeline}"
# Pinned: the reference must not change under us. Update deliberately (and the CI cache key follows).
NASA_COMMIT=f58b21df2c82969d8bd3e26a269bd7f5b9a770e1
if [ -d "$dest/.git" ]; then
  have=$(git -C "$dest" rev-parse HEAD 2>/dev/null || echo none)
  if [ "$have" = "$NASA_COMMIT" ]; then echo "already present at pinned commit: $dest"; exit 0; fi
  echo "existing $dest is at $have, expected $NASA_COMMIT -- remove it and rerun" >&2; exit 1
fi
git clone --filter=blob:none --sparse --no-checkout https://github.com/nasa/kepler-pipeline.git "$dest"
git -C "$dest" sparse-checkout set source-code/matlab/tps source-code/matlab/common parameters/tps_dv
git -C "$dest" checkout --quiet "$NASA_COMMIT"
echo "NASA code in $dest (set KEPLER_PIPELINE=$dest)"
