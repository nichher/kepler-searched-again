HIGH
- file/line: `tools/analysis/diff_image_periodic.py:224` and `:230-237`
  - code: `err_east=round(float(e[0]), 3)`, `err_north=round(float(e[1]), 3)`; and `combine`: `if not (np.isfinite(m['east_arcsec']) and m['err_east'] > 0 and m['err_north'] > 0): continue`
  - failure: A quarter group with one transit gives identical bootstrap samples, so `e[0]=e[1]=0`; after rounding to 3 decimals even tiny positive errors can become `0.000`. `combine` then silently drops the group. Long-period candidates often have one transit per quarter, so every group can be dropped and `res['centroid']`/`res['psf']` become `None` even when pixels detect the dip. This destroys the source-location/blend verdict.
  - fix: Do not round errors before combining; do not require `err > 0` to include a group, or compute/use a cadence-level position error when the block bootstrap has too few transits.
- confidence: sure

MED
- file/line: `tools/analysis/diff_image.py:83,92` and `tools/analysis/diff_image_periodic.py:79-80`
  - code: `good = ... & np.all(np.isfinite(flux...) | (ap.reshape(-1) == 0), axis=1)`; then `np.nan_to_num(F)` / `np.nan_to_num(F)` before per-pixel linear fits.
  - failure: NaNs are allowed wherever `ap == 0`, but are then silently replaced by `0` (and infinities by huge finite values) and fed into the per-pixel baseline fit. Pixels in the 1-pixel aperture-margin box can therefore get corrupted positive `diff` values (or zero-filled baselines). If such a pixel is in `box`, it can pull the difference-image centroid or bias `corr`/PSF fit toward/away from the wrong pixel, giving a wrong blend/source verdict.
  - fix: Track pixel-level finiteness and either exclude non-finite pixels/cadences per pixel when fitting, or restrict the analysis to pixels that are finite in all selected in/out-of-transit cadences instead of using `nan_to_num`.
- confidence: likely

MED
- file/line: `tools/analysis/diff_image_periodic.py:209-212`
  - code: comment says block bootstrap understates errors below 4 transits, but only `depth_err` is max’d with `depth_err_cad`; position errors at lines 219-224 use `e = np.nanstd(bs, 0)` alone.
  - failure: With 1-3 transits in a group, the block-bootstrap position error is understated (zero for 1 transit). This makes `offset_sigma`/`chi2` in `combine` too significant and can produce an apparent off-target or on-target claim that is not statistically justified, especially for long-period candidates where each quarter has few transits.
  - fix: Compute a cadence-level/additional position error floor when the number of bootstrap transits is small (analogous to `depth_err`), or exclude/report positions with too few transits as unreliable.
- confidence: sure (issue is explicit for positions) / likely (impact)

LOW/MED
- file/line: `tools/analysis/diff_image_periodic.py:276`
  - code: `w = np.array([1 / max(g['depth_err_ppm'], 1e-3) ** 2 for g in res_groups])`
  - failure: If `depth_err_ppm` is `nan`, Python `max(nan, 1e-3)` returns `nan` (because `1e-3 > nan` is false), so `w` contains NaN, `w.sum()` is NaN, and the combined `depth_ppm`, `depth_err_ppm`, and `pixel_detection_sigma` all become NaN, effectively losing the whole periodic stack. A group can produce NaN if bootstrap depth std is NaN (e.g., degenerate bootstrap/denominator). Not certain if reachable in normal data; mark check.
  - fix: use `np.nan`-safe filtering or `np.nan_to_num`/skip non-finite group errors before weighting.
- confidence: check

No other sure findings.
