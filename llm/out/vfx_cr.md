## Overall

No new blocker found. The substantive fixes are implemented correctly. One residual minor issue in threshold binning and one minor rounding remnant remain.

| Finding | Verdict | Severity |
|---|---|---|
| B1 | Fixed | — |
| B2 | Fixed, with 0.06″ bin-boundary imprecision | Minor |
| B3 | Fixed | — |
| S1 | Fixed; physics is correct to first order | — |
| S2 | Fixed | — |
| S3 | Fixed | — |
| S4 | Mostly fixed; `crowdsap` remains rounded before possible verdict use | Minor |
| S5 | Fixed | — |
| M1 | Fixed | — |

## 1. Finding-by-finding

### B1 — CI skipped CROWDSAP tests: fixed

`.github/workflows/tests.yml:9-14` now runs:

> `python3 -m pytest -q tests/py/test_vet_periodic.py tests/py/test_vet_v24.py`

The previously stranded test was renamed `test_v24_sap_ratio_judged_against_crowdsap` at `test_vet_v24.py:329`, and the manual runner now collects `test_*`, checks that there are 24, and requires all to start with `test_v24` (`test_vet_v24.py:445-450`). I count 24.

### B2 — warned blends counted as passed; no offset stratification: fixed, minor edge issue

`scorecard_summary.py:85-94` now reports on-target completeness both as pass-plus-warning and clean pass, while off-target outcomes are separated into:

> caught (fail); flagged (pass-with-warning); missed (clean pass)

It also stratifies off-target rows by offset and SNR (`scorecard_summary.py:96-109`).

Minor: `off_bin` uses `<8"`, `8-12"`, `>12"` at lines 67-69, although the actual rule is \(>11.94''\). A 11.97″ blend crosses the fail threshold but appears in the 8–12″ bin. This affects only 0.06″ of range, but the fix is trivial: use `11.94` as the boundary.

### B3 — SAP/PDC compared with wrong CROWDSAP average: fixed

`vet_periodic.py:524-531` computes `sap_ratio` from the in-transit SAP box mean and `crowd_intr` over the same in-transit cadences:

```python
ci = intr & np.isfinite(sres) & np.isfinite(cr)
out['crowd_intr'] = float(np.mean(cr[ci]))
```

That matches the unweighted cadence mean used by `box(sres, intr)`. `verdict` prefers `crowd_intr` and falls back to `crowdsap` for older rows (`verdict`, lines 765-770). The test with quarterly CROWDSAP \(0.1,0.1,0.1,0.9\) exercises exactly the previous failure (`test_vet_v24.py:356-371`).

### S1 — scorecard injections used idealised target-centred photocentre: fixed

See the physics check below. The neighbour model is now the default (`vet_scorecard.py:34`, `143-172`), while `--photocentre target` retains the idealised model.

### S2 — shard seed repetition: fixed

`vet_scorecard.py:124` creates:

```python
rng = np.random.default_rng(np.random.SeedSequence([a.seed, int(kic)]))
```

Draws therefore depend on the star, not on shard membership or ordering. The same star intentionally receives the same injection if processed twice.

### S3 — one-quarter failures, silent missing WCS, unsupported CD headers: fixed

- One-quarter rule: `vet_periodic.py:785-791` fails `centroid-offset` only when `cen_n_quarters_fit >= 2`; otherwise it warns `centroid-check centroid-one-quarter`.
- Missing WCS: `vet_periodic.py:611-614` sets `cen_no_wcs=1` when `centroid_on_sky` returns `None`; `verdict` emits `no-wcs` at lines 798-799. The all-NaN-CD case also reaches `None` through `centroid_on_sky:320-321`.
- CD headers: `load_lc` prefers a complete CD matrix and otherwise falls back to CDELT×PC (`vet_periodic.py:99-105`). The new FITS test covers CD-only headers (`test_vet_v24.py:403-421`).

### S4 — verdicts applied to rounded values: mostly fixed

`vet()` now stores raw `snr`, depths and significances; `verdict()` is called before `round_row()` in both `vet_periodic.py:905-920` and `vet_scorecard.py:176-178`. Boundary tests at 2.996, 2.9996/3.0004 px and 6.9996 SNR are present (`test_vet_v24.py:424-434`).

Minor remnant: `vet_periodic.py:429` still does

```python
out['crowdsap'] = round(float(np.nanmedian(cr)), 3)
```

That value is the verdict fallback if `crowd_intr` is absent. Thus a true median CROWDSAP of 0.0004 becomes 0.0 and can produce `sap-pdc-indeterminate` instead of the ratio test on a row lacking `crowd_intr`. Normal freshly vetted rows set `crowd_intr`, so this is minor. Fix: store raw `crowdsap` in `vet()` and add `crowdsap=3` to `OUT_ROUND`.

### S5 — pooled `cen_sig >= 5` warning unreachable: fixed

The pooled branch still handles \(>3\) px failures and \(1\!-\!3\) px warnings at `vet_periodic.py:782-784`, and the separate rule at lines 795-797 now uses `cen_sig_det` when pooled:

```python
if ((g('cen_sig_det') if pooled else g('cen_sig')) >= 5 ...
```

It correctly suppresses the warning when a centroid-offset failure already occurred. The test at `test_vet_v24.py:437-442` covers the previously unreachable case.

### M1 — CROWDSAP 0 mapped to 1: fixed

In `verdict`, CROWDSAP \(\le 0\) now produces `sap-pdc-indeterminate`, not a pass through division by 1 (`vet_periodic.py:765-771`). In `centroid_on_sky`, a finite non-positive quarterly CROWDSAP skips that quarter (`vet_periodic.py:285-292`), and the all-zero case becomes centroid-indeterminate and falls back to the pooled branch. The null-epoch code correctly reuses already-scaled `qdq` values rather than scaling them twice (`vet_periodic.py:293-310,333`).

## 2. Crowded-star photocentre physics

The model is correct to first order, in both sign and frame.

Let the target be at \(0\), the neighbours’ aggregate light centre be \(\mathbf n\), and \(C\) be CROWDSAP. The out-of-transit photocentre is

\[
\mathbf p=(1-C)\mathbf n.
\]

For an on-target transit, the whole-aperture fractional loss is

\[
\delta_{\rm ap}=C\,\delta_{\rm PDC},
\]

because PDC has removed the neighbour flux. To first order, the remaining light is more neighbour-weighted, so

\[
\Delta\mathbf x \simeq +\delta_{\rm ap}\mathbf p,
\]

toward the neighbours. The code gives this because `s_rel = -pc` and then applies another minus sign (`vet_scorecard.py:168-172`).

For a dimming source at \(\mathbf s\), removing fractional aperture flux \(\delta_{\rm ap}\) at \(\mathbf s\) gives

\[
\Delta\mathbf x \simeq -\delta_{\rm ap}(\mathbf s-\mathbf p),
\]

exactly as coded. More exactly the denominator \(1-\delta_{\rm ap}\) is omitted; with the scorecard’s maximum injected depth of 3000 ppm, that is at most about 0.3% of the shift.

The frame conversion is also right: \(\mathbf s,\mathbf n,\mathbf p\) are sky vectors in \((\Delta\mathrm{RA}\cos\mathrm{Dec},\Delta\mathrm{Dec})\), and `np.linalg.solve(cd, ...)` converts a sky displacement to pixels using the same convention as the vetter.

One interpretation caveat: the vetter consequently measures a blend’s displacement relative to the photocentre, \(|\mathbf s-\mathbf p|\), not relative to the target. Likewise, an on-target transit on a crowded star produces a fitted offset \(|\mathbf p|\). That is the real limitation the new scorecard is intended to expose, not an error in the injection model.

## 3. Effects of moving rounding

The main paths are safe:

- `vet_periodic.main()` calls `verdict()` before `round_row()`.
- `vet_scorecard.py` does the same and guards older vetter modules with `hasattr(m, 'round_row')`.
- `round_row` only changes finite float fields and does not alter `pass`, `fails`, or `warn`, so scorecard outcomes and `cen_path` are unaffected.
- Recursive phase-0.5 calculations now receive raw clipped values, which is the intended precision improvement.

The only other visible change is that `main()` calls `plot()` before rounding (`vet_periodic.py:907-908`), so plot titles can show full-precision SNR/depth values. That is cosmetic and has no verdict effect.

## 4. New blockers

None found.

## Merge recommendation

**Merge PR #13.** The two residual items—the 12″ rather than 11.94″ summary bin edge and the still-rounded fallback `crowdsap`—are minor and can be follow-up fixes; neither invalidates the corrected vetting or scorecard results.
