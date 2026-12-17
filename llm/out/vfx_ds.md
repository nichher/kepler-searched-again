## Findings status

**B1 — resolved (blocker).** `.github/workflows/tests.yml` now runs `python3 -m pytest -q tests/py/test_vet_periodic.py tests/py/test_vet_v24.py`; `test_vet_v24.py:445-450` has the `__main__` guard at the bottom and asserts 24 `test_` names. All tests are now collectable/run. No issue.

**B2 — partially fixed; should fix.** The outcome split is fixed: `scorecard_summary.py:85-94` reports clean pass, pass-with-warning and fail separately, and prints off-target `caught / flagged / missed`; `scorecard_summary.py:96-109` adds strata. But the off-target source-offset bin is now wrong for the default crowded model. `scorecard_summary.py:67-69` bins `off_arcsec`, while `vet_scorecard.py:145-171` makes the vetter infer `|src - P0|`, with `P0=(1-CROWDSAP) × neighbour light centre`, not `|src - target|`. Concrete failure: a 13" source with a 10" baseline photocentre in the same direction has true vetter offset ~3" and is legitimately missed, but lands in the `>12"` bin; the reverse can put a 16" effective blend in `<8"`. The on-target completeness table is binned only by crowding, but new on-target failures depend on `photocentre_arcsec=(1-C)*nb_off`, not crowding alone. Fix: record and bin the actual `|src - (1-C_q)nb|` (per-quarter median or depth-weighted equivalent) for `off`, and add a `photocentre_arcsec` bin for `on`. Also `crowd_med` is set to 1 for missing CROWDSAP (`vet_scorecard.py:138`), so the new `crowd_bin` “unknown” branch is effectively dead; preserve NaN or label missing.

**B3 — partially fixed; should fix.** `vet_periodic.py:524-531` now computes `crowd_intr`, and `verdict()` at `:765-771` prefers it. But `:531` is an unweighted cadence mean: `out['crowd_intr'] = float(np.mean(cr[ci]))`. For an on-target transit the SAP/PDC ratio is
`mean_intr(dip × CROWDSAP) / mean_intr(dip)`,
not `mean_intr(CROWDSAP)`. Concrete failure: transits/gaps leave different limb-darkened portions in quarters with very different CROWDSAP; the depth-weighted mean can differ enough near the factor-2 cut to flip `sap-pdc`. Also `box(sres, intr)` includes partial transits that `depth` excludes. Fix: weight by the same in-transit depth/event weights that determine `depth` (or compute SAP and PDC from the same surviving cadence/event set) and use that depth-weighted CROWDSAP. Add a test with uneven quarter/gap coverage, not only equal transit sampling.

**S1 — crowded photocentre model: first-order physics is correct, sign/frame correct; minor wording issue.** Code `vet_scorecard.py:168-172` implements `Δ = -ap_dip (src - pc)` with `pc=(1-C)N`. That is the correct first-order flux-weighted centroid: if a source at `S` dims by aperture flux fraction `α`, `ΔC=-α(S-C0)`. For an on-target transit `S=0`, `C0=(1-C)N`, so `Δ=+α C0`; i.e. away from the dimming target and toward the neighbours, not “towards the target” as the docstring says at `vet_scorecard.py:21`. The code sign is right; fix the comment. The sky frame is also right: `src`/`nb` are `(ΔRA cos dec, ΔDec)` degrees and `np.linalg.solve(cd, sky_vector)` converts through the FITS CD matrix to pixels. Caveat: `α=PDC_dip*CROWDSAP` is internally consistent with the injected SAP scaling, but `pc` uses per-cadence quarter CROWDSAP, so the model assumes a single neighbours' light centre per star. The known “source may lie outside aperture” limitation remains (docstring `:14-16`), still minor/non-blocking.

**S2 — fixed.** `vet_scorecard.py:124` uses `SeedSequence([a.seed, int(kic)])`; draws are now per star and independent of shard membership. No issue.

**S3 — fixed.** One-quarter fits now only warn (`vet_periodic.py:785-791`), missing WCS is named (`:611-614`, `:798-799`), and CDi_j headers are read (`:102-105`). Test coverage is present. No issue. The fallback default `o.get('cen_n_quarters_fit', 2)` at `:788` is conservative for old rows; acceptable.

**S4 — fixed for verdicts; minor residuals.** Raw values now reach `verdict()` and `round_row()` (`vet_periodic.py:709-727`, `:917-920`); scorecard explicitly calls `round_row()` after verdict (`vet_scorecard.py:176-178`). Residual: `out['crowdsap'] = round(...,3)` at `:429` remains used by the verdict fallback at `:765-767`, so a boundary `sap_ratio/cw` can still depend on a rounded CROWDSAP. Minor. Behaviour elsewhere: `plot()` is called before `round_row()` in `main()`, so plot titles now show full-precision `depth_ppm`/`snr`/`cen_sig` strings; cosmetic behaviour change, not a correctness issue. Any external caller of `vet()` that writes metrics directly must now call `round_row()`; repo callers do.

**S5 — fixed.** `vet_periodic.py:793-797` is now an independent `if` and selects `cen_sig_det` in the pooled branch, deduplicating warnings and suppressing it on a centroid failure. No issue.

**M1 — fixed.** `verdict()` warns `sap-pdc-indeterminate` for CROWDSAP <= 0 (`vet_periodic.py:768-771`); `centroid_on_sky()` skips non-positive quarters (`:289-292`), and all-zero leaves the fit indeterminate. No issue.

## New blockers

None found. The remaining issues are scorecard interpretation/weighting residuals (B2/B3), not crashes or wrong merge-blocking code.

## Merge recommendation

**Approve/merge PR #13**, with non-blocking follow-ups to (1) compute depth-weighted `crowd_intr` from the same cadence set as `depth`, (2) bin the scorecard by the actual source-minus-photocentre offset and by on-target photocentre distance, and (3) stop rounding `crowdsap` before the verdict fallback. Fix the “towards the target” docstring when convenient.
