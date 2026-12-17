Real bugs found:

1. `fa_star.sh:10-11` — `KIC=$1; OUT=$2; shift 2` does not validate arguments or enable `set -u`. If called with fewer than 2 args, `shift 2` fails but is ignored; `OUT` may be empty and later redirects target paths such as `/$V.search.txt`. Fix: `set -euo pipefail` and `KIC=${1:?KIC required}; OUT=${2:?OUT required}; shift 2`.

2. `fa_star.sh:38,40,43,64` (and `34`) — failed steps are swallowed. Export/Octave/search failures `continue`, so the variant is omitted from `timing.txt` and the script can still exit 0. Vetter failure at line 64 only echoes an error, then line 67 still prints `done: $n robust detections` and records timing as if valid. Invalid variant at line 34 silently `continue`s. This is a failed step not propagated, not a real zero-detection result. Fix: propagate failure with a nonzero script status; do not print `done` or append timing for failed variants; on vet failure skip copying metrics and mark the variant failed.

3. `fa_star.sh:55` — robust filter treats a missing `det` field as true: `kv.get('det', '1') == '1'`. The definition requires `det`, so a TCE row without `det` is incorrectly counted. Fix: `det = kv.get('det') == '1'` (or explicitly require the key and value `1`).

4. `fa_star.sh:14-24` — download cache is global, not keyed by KIC. `work/fits.ok` only records a count; running another KIC in the same working directory reuses the previous star’s `work/fits` files. Fix: key cache directory/ok file by `$KIC`/`$KICP`, or verify the downloaded filenames belong to `$KIC`.

Checked items with no bug found: `export_tps.py` KR_MASK converts BKJD to MJD correctly before applying `t0_mjd`, and `vet_periodic.py` applies VET_MASK to `lc['t']` in MJD, so the mask time systems match. KR_YEAR_PERM is passed to both search and vetter, and both `scramble_cols` and the vetter’s scramble use `dest_quarter(destination)` as “source year for this slot”, so the non-involutive permutation is applied consistently. Masked cadences remain gaps after scramble in the shown code (`present=False`/NaN `flux`/`sig`, and vetter sets bad `q` and NaN `pdc`/`sap` before scrambling); no masked-cadence leak found in the provided changes.
