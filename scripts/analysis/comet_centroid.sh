#!/bin/bash
# Committed centroid test for the two comet leads (Kitty TASK 38 code): MOM centroids + TPF difference image +
# Gaia DR3 neighbours; downloads from MAST and Gaia TAP. Results JSON in $OUT.
set -eo pipefail
pip install --quiet requests
python3 tools/analysis/comet_centroid.py --outdir "$OUT/data" 2>&1 | tee "$OUT/comet_centroid.log"
cp "$OUT/data/comet_centroid_results.json" "$OUT/" && rm -f "$OUT"/data/*.fits "$OUT"/data/*.fits.gz
