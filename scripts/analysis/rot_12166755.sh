#!/bin/bash
# KIC 12166755 vs its rotation (McQuillan 2014 Prot 23.50 d, Santos 2019 23.21 d), plus Kepler-7 b as a control.
set -u
python3 scripts/analysis/rotation_check.py 12166755 22.91204228 54970.907567 2.5 --prot 23.21 23.50 || echo "rot 12166755 failed"
python3 scripts/analysis/rotation_check.py 5780885 4.885488596 54966.777 5.16 || echo "rot kepler-7 failed"
