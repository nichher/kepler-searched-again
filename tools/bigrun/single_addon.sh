#!/bin/bash
# Big-run CPU add-on hook: single/double-transit search on the cached light curve. DISABLED by default
# (BR_SINGLE=0 in scripts/bigrun_star.sh): the plain box detector's pilot (branch single-transit 45f45695,
# 2026-12-17) did not validate (flipped control equal to real, 1 of 4 published candidates recovered, ~32 % of
# planted 500-1000 ppm transits found). Enable only after a validated detector lands; it must write OUT.
# Usage: single_addon.sh CACHE_DIR PID OUT
echo "single_addon: no validated single-transit detector on this branch" >&2
exit 3
