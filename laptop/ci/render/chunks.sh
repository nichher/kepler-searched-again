#!/usr/bin/env bash
# 12 real chunks of the PHerc0211 surface prediction (about 4 MB).   ./chunks.sh DIR
set -euo pipefail
mkdir -p "$1"
for x in 13 14 15; do for y in 13 14; do for z in 50 51; do
    curl -fsS --retry 5 -o "$1/$z.$y.$x" "https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0211/representations/predictions/surfaces/20250821151803-surface-20260413222639-surface-m7-L0-th0.2.zarr/0/$z/$y/$x"
done; done; done
