#!/usr/bin/env bash
# Fetch only the parts of NASA's Kepler pipeline this project uses (TPS, common, PDC/DV helpers),
# as a sparse, blobless clone. Usage: scripts/get_nasa_code.sh [dest]  (default: third_party/kepler-pipeline)
set -euo pipefail
dest="${1:-third_party/kepler-pipeline}"
# Pinned: the reference must not change under us. Update deliberately (and the CI cache key follows).
NASA_COMMIT=f58b21df2c82969d8bd3e26a269bd7f5b9a770e1
# TPS borrows helpers from PDC and DV (e.g. find_datagap_locations), so those come too.
PATHS="source-code/matlab/tps source-code/matlab/common source-code/matlab/pdc source-code/matlab/dv parameters/tps_dv"
# Release-skew fix (NASA bug #7, README): augment_outlier_vectors calls fill_outliers with 6 arguments,
# the released fill_outliers declares 5 and its body reads the 6th (fittedTrend), so TPS crashes after its
# first detection ("fill_outliers: function called with too many inputs"). Applied on every call, idempotent,
# so every runner (pods, laptop, RockPro64, CI) searches with the same code.
patch_nasa() {
  local fo="$dest/source-code/matlab/common/mfiles/wavelet/@waveletClass/private/fill_outliers.m"
  grep -q 'noiseEstimationByQuarterEnabled, fittedTrend)' "$fo" || \
    sed -i '0,/    noiseEstimationByQuarterEnabled)/s//    noiseEstimationByQuarterEnabled, fittedTrend)/' "$fo"
  grep -q 'noiseEstimationByQuarterEnabled, fittedTrend)' "$fo" || { echo "fill_outliers patch failed: $fo" >&2; exit 1; }
}
if [ -d "$dest/.git" ]; then
  have=$(git -C "$dest" rev-parse HEAD 2>/dev/null || echo none)
  if [ "$have" = "$NASA_COMMIT" ]; then
    git -C "$dest" sparse-checkout set $PATHS   # older clones lack pdc/dv
    patch_nasa
    echo "already present at pinned commit: $dest"; exit 0
  fi
  echo "existing $dest is at $have, expected $NASA_COMMIT -- remove it and rerun" >&2; exit 1
fi
git clone --filter=blob:none --sparse --no-checkout https://github.com/nasa/kepler-pipeline.git "$dest"
git -C "$dest" sparse-checkout set $PATHS
git -C "$dest" checkout --quiet "$NASA_COMMIT"
patch_nasa
echo "NASA code in $dest (set KEPLER_PIPELINE=$dest)"
