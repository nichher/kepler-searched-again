1. **SAP/PDC vs CROWDSAP — physics is right, but the scalar comparison is incomplete.**
   - For a constant crowding `c`, the relation `SAP depth / PDC depth ≈ c` is correct, and the new test is the right one. A missing/non-finite/non-positive `crowdsap` falls back to 1, and a NaN `sap_ratio` makes the chained comparison false, so it fails conservatively without raising.
   - **Per-quarter crowding:** the scorecard injects `sap *= 1 - dip*crowd` cadence-by-cadence, so the measured ratio is a transit-weighted effective crowding, roughly `Σ w_i c_i / Σ w_i`. If `o['crowdsap']` is a per-star median/mean across all cadences, transits falling preferentially in unusually crowded or uncrowded quarters will fail or pass incorrectly. Fix: set `o['crowdsap']` to the effective crowding over the same in-transit cadences/weights used for `sap_ratio` (or compare per-quarter ratios). `verdict()` cannot fix this from one scalar alone.
   - **CROWDSAP near zero:** positive but very small `c` makes the factor-of-two window around `sap_ratio/c` impossible to satisfy once the expected SAP dip `c*depth` is below the SAP photometric noise; a true transit will fail from a noisy SAP depth. Treat the check as inconclusive/pass when `c*depth` is not detectable, or make it uncertainty-aware. Do not clamp positive small `c` to 1. Also distinguish missing/invalid CROWDSAP from a real near-zero value; `<=0 -> 1` is only a legacy fallback, not the physical limit.

2. **Centroid injection — per-cadence dip is correct, but the injected shift is too large by `1/CROWDSAP`.**
   - The sign and frame are right: with the source at tangent-plane offset `s`, the photocentre moves toward `-s`; `solve(cd, -src)` converts that sky offset into that quarter’s pixel frame.
   - The general first-order result is
     `Δr = -d_ap (s - c0)`, where `d_ap` is the fractional drop of **total aperture/SAP flux** and `c0` is the out-of-transit photocentre. Under the scorecard’s documented assumption `c0≈0`, `Δr≈-d_ap s`. There is no extra dilution factor if `d_ap` is already the observed aperture fractional dip.
   - **But the code’s `dip` is a PDCSAP depth**, as shown by `pdc *= 1-dip` and `sap *= 1-dip*crowd`. The raw aperture fractional drop is therefore `d_ap = dip*crowd`, not `dip`. The code currently adds `dip[sel]*upix`, so the synthetic centroid shift is too strong by `1/crowd`. Fix:
     ```python
     shift = dip[sel] * crowd[sel]
     lc['cx'][sel] += shift * upix[0]
     lc['cy'][sel] += shift * upix[1]
     ```
     using the per-cadence `crowd`, which also handles quarter-to-quarter crowding variation. If `dip` were ever redefined as the SAP/total-aperture fractional dip, then `-dip*s` would be the correct first-order formula without an extra factor.

3. **Workflow / output directory — `out/` fix is fine; `pipefail` is placed too late.**
   - Both `mkdir -p out` and the final `os.makedirs(os.path.dirname(a.out) or '.', exist_ok=True)` are correct.
   - `python3 ... 2>&1 | tail -3` with `pipefail` does catch a nonzero Python exit even though `tail` returns 0. However, `set -o pipefail` is on the line after the `grep … | awk … > /tmp/stars.txt` pipeline, so it does not protect that earlier pipeline. If the star-list file is missing, `grep` can fail while `awk` succeeds, leaving an empty `/tmp/stars.txt` and again producing a header-only CSV with a successful job. Fix: put `set -euo pipefail` at the very start of the `run:` block, before the `grep | awk` line, then create `out/` on a separate line.
