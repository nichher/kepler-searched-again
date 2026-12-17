## Recommendation up front

**Merge PR #13 only after the fixes below. Do not base the merge decision on the current scorecard headline numbers.** The core sky-centroid idea is sound and several past review points are genuinely fixed (full 2-D covariance, gap-aware windows, Hessian-stability and convergence → indeterminate, raw `snr_clip`). But the newest CROWDSAP change is effectively untested in CI, the SAP expectation uses the wrong crowd statistic, and the scorecard's blend metric is mis-labelled in a way that can mislead the merge decision in either direction.

---

### Blockers

**B1. CI silently never runs the two tests added “today” (CROWDSAP).**
`tests/py/test_vet_v24.py:370-374` (diff):
```python
if __name__ == '__main__':
    for name, f in list(globals().items()):
        if name.startswith('test_v24'):
            f(); print('ok', name)
```
This block executes *before* `test_sap_ratio_judged_against_crowdsap` (line 376) and `test_v24_crowded_offset_scaled_by_crowdsap` (line 391) are even defined, and the former doesn't start with `test_v24` anyway. CI runs the file as a script (`tests.yml`: `python3 tests/py/test_vet_v24.py`), not pytest, so both CROWDSAP tests are dead code in CI while appearing to cover the riskiest change in the PR.
*Fix:* move the `__main__` runner to the end of the file, rename the SAP test to `test_v24_…`, and add a guard that the expected number of tests ran.

**B2. The scorecard's blend headline is not measuring what its label claims.**
`scorecard_summary.py:58-62`: `good = pass + pass-with-warning`, printed for `off` as “blends passed (should be ~0)”. But `vet_scorecard.py:121` draws offsets uniformly in 4–15″, while `verdict` fails a centroid only at `cen_offset_pix > 3` px = 11.94″ (`vet_periodic.py:735`). Roughly three quarters of injected blends are *by construction* in the 1–3 px regime the vetter deliberately only warns on. Counting `pass-with-warning` as “passed” then conflates “flagged for a difference image” with “leaked”. The result will look terrible for both versions for a reason unrelated to v2.4, and the v2.3↔v2.4 delta is compressed into the ~27 % of cases above 12″.
*Fix:* report clean-pass / pass-with-warning / fail separately, and stratify `off` results by injected offset (e.g. <8″, 8–12″, >12″). Only the last bin tests the fail rule; the middle bins test warning recall.

**B3. SAP/PDC is judged against a mission *median* CROWDSAP, but the measured ratio is a transit-weighted mean.**
`vet_periodic.py:416` stores `crowdsap = nanmedian(cr)` over cadences; `verdict` (720-721) tests `0.5 < sap_ratio/crowd < 2`. If crowding varies by quarter (it does — different apertures per season) and transits are concentrated in low-crowd quarters, the expected SAP ratio is the in-transit-weighted crowd, not the cadence median. Concrete failure: quarters at crowd 0.2 carrying most transits, median 0.9 → a real planet's ratio ≈0.2 gives 0.2/0.9 = 0.22 → `sap-pdc` false rejection; the reverse geometry passes a blend. The centroid code already does this correctly per quarter (`centroid_on_sky`, cq per quarter); the verdict does not.
*Fix:* compute the crowd expectation in `vet()` weighted like the SAP depth itself (in-transit cadences per quarter), store that, and test against it. Add a varying-crowd verdict test — the current one only uses constant crowd.

---

### Should fix

**S1. The scorecard injection is the vetter's own forward model, with the photocentre pinned to the target.**
`vet_scorecard.py:148-154` plants exactly `shift = −dip × crowd × CD⁻¹(src)`, which is precisely the model `centroid_on_sky` fits (same CD convention, same crowd scaling); the docstring concedes (lines 14-16) the baseline photocentre is assumed at the target and aperture membership is unchecked. Both failure modes that motivated v2.4 in real data — photocentre displaced from the target by a bright neighbour, and CROWDSAP ≪ 1 amplifying a modest shift via `dq *= cq` (`vet_periodic.py:533`, a 0.6″ shift becomes a 12″ fitted offset at crowd 0.05) — are absent by construction. On-target injections never move the centroid at all, so crowded on-target false rejection is untestable here. This flatters v2.4.
*Fix:* add a variant with the photocentre offset from the target (drawn from real neighbour geometry) and on-target shifts `depth×crowd×(target−photocentre)`; report completeness vs crowd. Until then, treat the scorecard as a self-consistency test, and require the DR25 confirmed/FP re-vet (the standard already used for v2.1/v2.2, quoted in the module docstring) as the actual gate for the centroid and CROWDSAP changes. None is included for v2.4.

**S2. Shard seeds make the “595-star” sample far less diverse than it looks.**
`scorecard.yml:30`: `--seed $((20261216 + shard))`. Each shard's RNG restarts, so the first star in every shard gets identical (P, depth, offset, b), the second likewise, etc. — ~75 unique parameter draws repeated 8×. `scorecard_summary.py:10` already concedes Wilson intervals are optimistic for within-star correlation; this cross-shard correlation is undisclosed and further shrinks the effective sample.
*Fix:* seed per star, e.g. `SeedSequence([seed, int(kic)])`, so draws are independent of sharding.

**S3. A one-quarter offset fit can fail a candidate, with no consistency requirement and no record.**
In `centroid_on_sky`, `fitq` (line 580) can contain a single quarter; the 2-parameter offset is then just that quarter's shift/depth, and `verdict` fails at sig ≥ 3 and > 3 px. A quarter-local centroid systematic (focus/thermal drift at the transit phase in one season) becomes a mission-level rejection — exactly what per-quarter combination was meant to protect against. Similarly, if no quarter has WCS, `centroid_on_sky` returns `None` and the old detector values silently stand (`vet_periodic.py:591` only sets flags when `sky is not None`), with no warning that the sky test never ran; `load_lc` also only understands `CDELT×PC` in HDU 2, not `CD1_1`-style headers.
*Fix:* require ≥2 fit quarters for a *fail* (otherwise pooled/warn path), emit a `no-wcs` warning when `sky is None`, accept `CDi_j` keywords, and add tests for 1-quarter and missing-WCS light curves. The test suite currently only exercises the happy 4-quarter path.

**S4. Verdict thresholds still operate on rounded values — the very bug fixed for `snr_clip`.**
`vet()` rounds `cen_sig` (619), `cen_offset_pix` (620, 3 dp) and `sap_ratio` (511, 2 dp) *before* `verdict` compares them. A true offset of 3.0004 px rounds to 3.000 and passes; a `cen_sig` of 2.996 rounds to 3.00 and can fail. With the new division by crowd, `sap_ratio` rounded to 0.01 at crowd 0.08 carries ±6 % error into a strict `> 0.5` boundary. All verdict unit tests hand in exact values, so nothing catches this.
*Fix:* keep raw floats in the row for verdict (round only in the CSV writer, as done for `snr_clip` at 858-859), and add boundary tests at 2.996/3.0004.

**S5. Warning logic has a hole in the pooled branch.**
`vet_periodic.py:732-739`: when `pooled`, a strong detector shift with offset ≤ 1 px gets no `centroid-check` (the inner `elif` needs > 1 px), and the outer `elif cen_sig >= 5` warn is unreachable because it's chained to the `if pooled` branch. The two KICs that motivated the ≥5 rule (9412623, 10121344) would not warn if their rows were pooled/uncalibrated.
*Fix:* make the `cen_sig_det >= 5` (pooled) / `>= 5` (per-quarter) warning an independent `if`, and test the pooled + small-offset case.

---

### Minor

- **M1. CROWDSAP = 0 is handled inconsistently.** `load_lc:79-83` now (correctly) keeps 0 as valid, but `verdict:720` and `centroid_on_sky:532` both map `crowd <= 0` → 1. For the verdict this happens to fail safely (ratio ≈ 0), but the fitted centroid offset at crowd 0 is then meaningless rather than indeterminate. Map crowd = 0 to indeterminate/fail explicitly, and test it — the new test table covers NaN but not 0.
- **M2. Null calibration is a 3–6-sample median with no sanity check on the max.** `cen_null_max_sig` is recorded (line 586) but never used; one contaminated null epoch (eccentric EB secondary landing on a `CEN_NULL_PHASES` epoch) among three sets the scale. Median-of-3 is fragile; consider requiring ≥4 nulls for a *fail-grade* calibration or warning when `cen_null_max_sig` ≫ the median-based scale. The dedicated test (`test_v24_null_offsets_when_transits_miss_quarters`) asserts only that the count reaches 3, with `fix_dq` monkeypatched to a fictitious quarter 999 — it would pass even if the resulting scale were badly wrong.
- **M3. `test_v24_unstable_hessian_is_indeterminate`** monkeypatches `np.linalg.eigvalsh` globally and alternates by call count; any future internal use of `eigvalsh` (e.g. in `window_cov`) silently changes what is being faked. Patch at the module's Hessian helper or inject the disagreement via a crafted likelihood instead.
- The coverage test (60 seeds, ≥52 hits) and the red-noise calibration test (8 seeds, median in 0.5–2.2) are good in spirit but loose; they would not detect a ~20 % error under-sizing. Acceptable once B1 is fixed, but note they are the *only* calibration evidence.

### Are the tests adequate otherwise?

Mostly yes for the algebra: correlated MOM noise with the real KIC 11259686 CD matrix, dilution-varying quarters, genuine module-13 season matrices from the CD survey, gap-crossing windows, and a real-FITS WCS check against astropy are well designed and would catch the historical detector-frame cancellation bug. The gaps are precisely at the new edges: CROWDSAP extremes and variation, missing/degenerate WCS, one-quarter fits, and verdict rounding — i.e. where real candidates, not synthetic ones, will live.

### Verdict

**Merge after B1–B3 and S3–S5** (S1–S2 can be fast follows only if the DR25 held-out re-vet is supplied with the PR). The scorecard **as currently summarised is not sound enough to base the decision on**: B2's labelling, B3/S1's matched-model and median-crowd issues all push in v2.4's favour or obscure its effect. With stratified blend reporting, per-star seeding, and a confirmed-planet/FP regression run, it would be a sound *relative* v2.3-vs-v2.4 comparison.
