#!/bin/bash
set -u
pip install --quiet pandas
python3 scripts/analysis/vet_null.py 12166755 22.91204 54964.777627 2.5
python3 scripts/analysis/vet_null.py 5780885 4.885488596 54966.777 5.16
