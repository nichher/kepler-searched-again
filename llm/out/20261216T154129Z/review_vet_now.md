## Review verdict

**I would not use the present KBonus inverted-control results to estimate the false-alarm rate.** There is a definite inversion bug: the converter writes the FITS files before inverting the flux. There are also two classification bugs that can remove genuine candidates before the vetter ever sees them.

In the periodic vetter, the most consequential problems are contamination of the secondary-eclipse test by the primary transit, inconsistent use of clipped events, and combining centroid measurements in different detector coordinate systems.

This is a static review of the four supplied listings. I have distinguished demonstrable implementation errors from scientific choices that need validation against actual light curves. I have not assumed the contents of the unprovided `vet_events.py`, `export_tps.py`, or KBonus FITS headers.

## 1. KBonus conversion and classification

### 1. Critical — `--invert` does not invert the saved light curves

**File:** `tools/kbonus/kbonus_to_llc.py:82–106`; `tools/kbonus/vet_pilot.sh:26,31,60`

The converter constructs the FITS columns at lines 82–92 and writes the file at line 99. It only inverts `flux` at lines 103–105, where the result affects the good-quarter count but not the file.

The vetting wrapper requests `--invert` from the converter, but does not itself set `VET_TRANSFORM=invert` for the vetter.

**Concrete case:** A quarter with median flux 100 and a brightening to 101 should contain a dip to 99 in the inverted control. The saved `PDCSAP_FLUX` still contains 101. Unless an ambient environment variable happens to supply the inversion, the vetter evaluates the opposite signal from the one TPS detected.

This invalidates the intended end-to-end inverted-control experiment.

**Smallest fix:** Move lines 103–105 immediately before line 82. Ensure the wrapper does not additionally invert the same data through `VET_TRANSFORM`.

Also distinguish normal and inverted cache entries, or invalidate existing manifests when changing modes. Otherwise line 26 of the wrapper can reuse a normal cache for an inverted run even after the converter is fixed.

---

### 2. High — Harmonic period matches bypass the epoch requirement entirely

**File:** `tools/kbonus/pilot_summary.py:9–11,52–65,92–96`

The documented leakage classification requires both a matching period or harmonic **and** matching epochs. Line 64 instead accepts every non-unity harmonic match, regardless of phase.

**Concrete case:**

- Known planet: period 10 d, epoch 55000 MJD.
- Background detection: period 20 d, epoch 55003 MJD.
- Duration: 3 h, giving a 0.25 d tolerance.

The epochs disagree by 3 d modulo 10 d. Nevertheless, the source is labelled `leak` because the period ratio is 2. It is then excluded by `vet_pilot.sh:20`.

An alias has multiple possible event numbers, not an arbitrary epoch.

The repeat-leak logic at lines 92–95 has the same problem: an unrelated later detection can inherit a leakage classification from period alone.

**Smallest fix:** For an integer harmonic match, fold the epoch difference on the shorter fundamental event spacing and require agreement:

```python
base = min(d['P'], P)
dt = abs((d['E'] - E + 0.5 * base) % base - 0.5 * base)
if dt < tol:
    return f'{lab}:{srcn}:{disp}:kic{k}'
```

Apply equivalent epoch agreement to repeat leakage. For slightly unequal periods over a long baseline, compare predicted events near a common observing epoch.

---

### 3. High — The systematics classifier counts detections, not distinct other sources

**File:** `tools/kbonus/pilot_summary.py:100–107`

The comment specifies coincidence with at least **two other sources**. Line 106 counts matching rows.

**Concrete case:** Source A has a 12 d detection. Source B detects the same signal on passes 1 and 2. No other source matches.

A receives `coinc = 2` and is classified `systematic`, even though there is only one other source. Conversely, each B row sees only one matching source A. This can suppress genuine candidates.

**Smallest fix:**

```python
r['coinc'] = len({
    o['pid'] for o in rows
    if o['pid'] != r['pid'] and _same(r, o)
})
```

If multiple PIDs can represent the same Gaia source, use the Gaia identifier instead.

---

### 4. Medium — Coincidence is not a symmetric relation

**File:** `tools/kbonus/pilot_summary.py:101–106`

`_same(a, b)` folds the epoch difference using A's period, whereas `_same(b, a)` uses B's period. The relative-period comparison is also directional.

**Concrete case:** Periods 20.00 and 20.08 d, epoch difference 19.55 d.

- Folded on 20.00 d: difference 0.45 d, a match.
- Folded on 20.08 d: difference 0.53 d, not a match.

Both periods satisfy the 0.5% condition. This creates inconsistent coincidence counts even after fixing finding 3.

**Smallest fix:** Use a symmetric relative-period comparison and a common reference period for folding, for example their mean. Preferably compare the predicted events at a common mission reference time.

---

### 5. Medium — The converter's automatic flux selection treats failed zero-flux fits as usable PSF photometry

**File:** `tools/kbonus/kbonus_to_llc.py:65–81,106–108`

The `auto` selector counts finite PSF fluxes, including zero and negative values, while the converter subsequently declares those same values unusable.

**Concrete case:** A quarter has 80% zero-valued failed PSF fits, 20% valid PSF measurements, and 100% valid SAP measurements. `fpsf` is 1.0, so `auto` chooses PSF. After line 81 only 20% remains usable, potentially losing the quarter or the entire source.

**Smallest fix:** Select the flux source using the same usable-cadence predicate used for the good-quarter count:

```python
psf_ok = (
    np.isfinite(psf) & (psf > 0) &
    np.isfinite(psfe) & (psfe > 0)
)
fpsf = psf_ok.mean()
```

This does not affect the pilot wrapper's explicit `--flux flat` path, but does affect the converter's default mode.

## 2. Periodic vetting — scientific correctness

### 6. High — The secondary-eclipse search can rediscover the primary transit

**File:** `tools/analysis/vet_periodic.py:207–214,298–309,420–422`

The secondary scan starts at phase 0.1, but does not exclude the primary transit. A secondary box overlaps the primary whenever its centre is less than one transit duration from phase zero.

**Concrete case:** A 1 d period, 4 h duration, isolated, high-SNR box transit with no secondary.

The primary occupies phases approximately −0.0833 to +0.0833. The first secondary box, centred at 0.1, covers 0.0167 to 0.1833. Approximately 40% of that box contains the primary transit.

The measured secondary can therefore be approximately 40% of the primary depth, far above the 3% cutoff, and a genuine planet can fail `secondary`.

**Smallest fix:** Skip overlapping secondary windows:

```python
for p0 in np.arange(0.1, 0.9, max(dur / P / 2, 0.002)):
    if min(p0, 1 - p0) * P < dur:
        continue
```

This should be tested with injected short-period, long-duration planets having no secondary eclipse.

---

### 7. High — An event rejected by the clip can still supply the main-run detection SNR

**File:** `tools/analysis/vet_periodic.py:230–232,267–282,417–429`

The code correctly computes `snr_clip`, but requires it only for KBonus. The ordinary vetter allows a rejected event to supply the SNR that admits a candidate, even though that event is absent from the consistency and dominance tests.

The comment at lines 278–280 explicitly recognises this failure mode.

**Concrete case:** With equal per-event errors of 1, consider 100 events, 99 having depth 0.65 and one having depth 8.

- Unclipped SNR: `(99 × 0.65 + 8) / 10 = 7.235`.
- After removing the outlier: `0.65 × sqrt(99) ≈ 6.47`.
- The remaining events are perfectly consistent, with a maximum share of approximately 1%.

The ordinary run can pass the SNR, consistency and dominance tests despite the surviving signal being below the stated detection threshold.

**Smallest fix:** Require `snr_clip >= min_snr` in both modes. Retain raw `snr` as a diagnostic. Re-evaluate the held-out completeness and false-positive rates because this deliberately changes the main-run selection.

---

### 8. High — The phase-0.5 depth ratio mixes clipped and unclipped populations

**File:** `tools/analysis/vet_periodic.py:231,281–289,393–399,446–450`

The phase-0.5 numerator is a clipped depth measured with unfloored errors. The denominator is the **unclipped** primary depth.

A primary outlier that was explicitly rejected can therefore suppress the antiphase or half-period test.

**Concrete case:** 99 primary events at 100 ppm and one 1,100 ppm glitch, with equal errors and the glitch successfully clipped. The phase-0.5 signal is a well-measured −42 ppm brightening.

- Current ratio: `−42 / 110 ≈ −0.382`, below the absolute 0.4 threshold.
- Consistently clipped ratio: `−42 / 100 = −0.42`, above the threshold.

The candidate avoids the intended antiphase rejection.

**Smallest fix:** Calculate the primary clipped depth beside `snr_clip`:

```python
depth_clip = np.sum(wr * d[keep]) / np.sum(wr)
```

Use `depth_clip` for the validity check and denominator at lines 397–398. Save it separately in the metrics.

---

### 9. High — Centroid vectors from different Kepler orientations are averaged before alignment

**File:** `tools/analysis/vet_periodic.py:79–81,326–345,430–434`

`MOM_CENTR1` and `MOM_CENTR2` are detector-coordinate measurements. Kepler rolls approximately 90° between observing seasons. Subtracting a per-quarter trend removes the centroid baseline but does not rotate the residual displacement vector into a common sky coordinate frame.

Line 333 averages each detector-coordinate component over the entire mission.

**Concrete case:** A contaminating eclipsing source produces equal physical shifts of 4 millipixels on the sky. In successive detector orientations, the measured vectors can be approximately:

```text
(+4, 0), (0, +4), (−4, 0), (0, −4) mpix
```

With comparable coverage, the reported mission-average vector is zero. A significant off-target signal can escape the centroid veto.

**Smallest fix:** Measure centroid shifts and their uncertainties separately by quarter or season. Rotate the vectors into a common sky frame using the relevant orientation/WCS information before combining them. If that information is unavailable, use a calibrated joint test of the season-specific shifts rather than the mean detector-coordinate vector.

---

### 10. High — The centroid offset uses a depth measured in a different photometric system

**File:** `tools/analysis/vet_periodic.py:212–213,311,326–345,425–434`; `tools/kbonus/kbonus_to_llc.py:69–74,85–91`

For a flux-weighted aperture centroid, the displacement depends on the fractional flux lost **in that aperture**. The code divides by the PDCSAP depth, or the KBonus PSF/flattened-PSF depth, rather than the corresponding aperture depth.

This is especially problematic for KBonus: lines 426–427 already recognise that the aperture and PSF measurements can be dominated by different stars. Nevertheless, the centroid veto remains enabled.

**Concrete case:** The fitted source loses 5,000 ppm, while the total aperture loses only 1,000 ppm because of dilution. A contaminant 4 pixels from the photocentre can produce approximately 0.004 pixels of centroid motion. The code reports:

```text
0.004 / 0.005 = 0.8 pixels
```

rather than approximately 4 pixels. Even a significant displacement then evades the offset threshold.

**Smallest fix:** Use the fractional depth in the same aperture and on the same cadences as the centroid measurement. For an aperture fractional loss `δ`, the exact offset-from-photocentre magnitude in the simple difference-flux model is `|shift| × (1−δ)/δ`.

For KBonus, first verify that `CENTROID_COLUMN/ROW` represent the required aperture photocentre. If they do not, disable this hard veto for KBonus and report the centroid measurement as unavailable until an appropriate model is implemented.

---

### 11. Medium — The season test does not fully exclude two-quarter transits

**File:** `tools/analysis/vet_periodic.py:185–186,352–354,369–385`

A transit spanning multiple quarters is correctly marked `q = -1`. It is excluded from each season's depth at line 380, but remains in `dall` at line 376.

Both the seasonal chi-square and the minimum-depth fraction therefore use a reference mean containing events explicitly excluded from the seasonal groups.

**Concrete case:** The valid single-quarter events have the same mean depth in every season. A deeper two-quarter transit changes `dall`, producing a nonzero seasonal chi-square even though the included season means agree exactly.

**Smallest fix:** Compute a separate seasonal reference mean:

```python
season_sub = sub & (q_ >= 0)
dseason, _ = wm(season_sub)
```

Use `dseason` in lines 382 and 384. Keep the existing selection for the half-mission test.

---

### 12. Medium — Event-count requirements are evaluated before clipping

**File:** `tools/analysis/vet_periodic.py:224,267–276,395–399,418,443–450`

`n_tr` and `ph05_n` count windows before clipping. The SNR and share checks for the phase-0.5 signal operate after clipping.

For example, with `--min-events 5`, five primary windows of which one is rejected still satisfy the event-count requirement. Likewise, five phase-0.5 windows with one rejected can trigger a hard failure supported by only four surviving windows.

This conflicts with describing the v2.3 tests as being based on the retained transits.

**Smallest fix:** Preserve both counts, but apply the retained-event requirement explicitly:

```python
n_kept = o['n_tr'] - o['n_clip']
ph05_kept = o['ph05_n'] - o['ph05_nclip']
```

Use these in the respective minimum-event comparisons. If the intention is instead a minimum number of observed windows regardless of subsequent rejection, document that distinction explicitly.

---

### 13. Medium — The odd/even veto silently passes when one parity is absent

**File:** `tools/analysis/vet_periodic.py:290–297,419,453–456`

If all covered events have the same parity, `wm()` returns NaNs for the other group. The resulting `odd_even_sig` is NaN.

The comparison `NaN >= 3` is false, so the test neither fails nor produces a warning. This is not equivalent to the documented requirement `odd_even_sig < 3`.

**Concrete case:** Events numbered 0, 2, 4 and 6 have good coverage, while all intervening events fall in gaps. The candidate can be reported as passing despite no odd/even comparison having been made.

**Smallest fix:** At minimum, add a `no-odd-even` warning when the statistic is nonfinite. If the documented requirement is mandatory, treat the missing comparison as an explicit failure or incomplete-vetting result.

The same unavailable-versus-passed distinction would be useful for missing centroid measurements.

---

### 14. Medium — The running-median and red-noise calculations join cadences separated by gaps

**File:** `tools/analysis/vet_periodic.py:128–137,146–155,199–216`

The vetter removes bad-quality, missing and known-transit cadences before detrending. `detrend()` then uses a rolling window by **row number**, not elapsed time. `noise_per_window()` further compresses the out-of-transit values before reshaping them into nominally consecutive windows.

**Concrete case:** Within one quarter, two observations separated by a five-day gap become neighbouring array entries. A nominal one-day median can use data from both sides of that gap, and a transit-length noise window can join samples separated by days.

That changes both the interpolated baseline and the estimate of correlated noise around gaps. The latter can make a detection appear more significant than it should.

**Smallest fix:** Preserve the cadence grid with invalid measurements represented by NaNs, or split the time series into contiguous cadence runs. Compute running medians in actual time/cadence coordinates and calculate red-noise means only from genuinely consecutive out-of-transit windows.

---

### 15. Medium — The known-signal CSV used by the pilot is silently incompatible with the vetter

**File:** `tools/analysis/vet_periodic.py:504,514–520`; `tools/kbonus/pilot_summary.py:23,35–41`

The pilot's default known-signal catalogue uses `epoch_bkjd`. The periodic vetter expects `epoch_mjd` and catches `KeyError` for each individual row.

**Concrete case:** Running the vetter with:

```text
--known data/known/all_known_signals.csv
```

when that file has the schema shown in `pilot_summary.py` results in every known signal being skipped. The run completes with no indication that known-transit masking was disabled.

This is a particularly dangerous failure because the published validation statistics depend on masking known signals.

**Smallest fix:** Validate the header once before processing rows. Accept either `epoch_mjd` or `epoch_bkjd`, converting the latter using `BKJD_TO_MJD`. Reject an unsupported schema and report malformed-row counts. Also require finite, positive periods and durations before adding a mask.

---

### 16. Medium — Decisions are made on rounded metrics

**File:** `tools/analysis/vet_periodic.py:232,277,282,297,308,311,341–345,388–399,410–452`

The stored metrics are rounded before `verdict()` evaluates them, changing several stated cutoffs.

Examples:

| Actual value | Stored value | Consequence |
|---|---:|---|
| SNR 6.996 | 7.00 | Passes a 7.0 floor |
| Odd/even 2.996 | 3.00 | Fails despite being below 3 |
| Maximum share 0.4996 | 0.500 | Fails despite being below 0.5 |
| SAP ratio 0.504 | 0.50 | Fails despite being above 0.5 |
| Half-mission z 4.004 | 4.00 | Avoids rejection |

Centroid offsets additionally use already rounded millipixel components.

**Smallest fix:** Keep full-precision metrics through `verdict()` and round only when formatting the CSV and plots. Add boundary tests on both sides of every threshold.

---

### 17. Medium — The reported share of SNR² is not actually a share of SNR²

**File:** `tools/analysis/vet_periodic.py:15–16,277,284–288`

The implementation uses `w*d*abs(d)`, rather than `w*d**2`. Opposite-sign events subtract from the denominator.

**Concrete case:** Equal-weight depths `[1, 1, 1, −1.1]` produce:

- Current maximum share: `1 / (3 − 1.21) ≈ 0.559`.
- Share using squared contributions: `1.21 / 4.21 ≈ 0.287`.
- Share using only positive dips: `1 / 3 ≈ 0.333`.

The current metric triggers `one-event` in this example, while neither natural interpretation of the documented quantity does. It can also exceed 1.

The phase-0.5 statistic has the same signed-denominator issue.

**Smallest fix:** Decide which statistic is intended. For the documented SNR² share, use `w*d**2`. For dominance by events of the signal's own sign, zero the opposite-sign contributions rather than subtracting them. If the signed statistic is intentional, rename and document it and validate its cutoff separately.

## 3. Parallel vetting and output integrity

### 18. High — Parallel metrics merging can fail because worker CSV schemas differ

**File:** `tools/analysis/vet_periodic.py:225–229,530–539`; `tools/kbonus/vet_pilot.sh:65–76`

Each worker builds its own CSV schema from the keys of the rows it produced. The merger takes the header from the first nonempty worker and never expands it.

**Concrete case:** With two workers:

- Worker 0 contains only `no-data` candidates, so its header lacks most scientific metrics.
- Worker 1 contains normal candidates with `snr`, `depth_ppm`, `chi2_p_clip`, etc.

The merged `DictWriter` raises `ValueError` on Worker 1's extra fields. The merged file can already contain a partial result.

**Smallest fix:** Construct the ordered union of all worker headers before writing:

```python
fn = []
for j in range(n):
    ...
    with open(m, newline='') as f:
        rd = csv.DictReader(f)
        for key in rd.fieldnames or []:
            if key not in fn:
                fn.append(key)
        rows.extend(rd)
```

Write the result to a temporary file and rename it after successful completion. Verify the merged row count against the number of rows assigned to workers.

---

### 19. High — Candidate rows can be silently dropped by the default `--top` limit

**File:** `tools/analysis/vet_periodic.py:496,522`; `tools/kbonus/vet_pilot.sh:56–60,65–76`

The default is `--top 100000`, and the wrapper does not override it. This limit is applied independently to every worker.

**Concrete case:** With `VET_JOBS=1` and 100,001 eligible detections, the final detection is silently omitted. The vetter exits successfully, and the merger merely prints its row count without comparing it to the input.

This becomes a material risk when scaling beyond the pilot.

**Smallest fix:** Make the default `--top` value `None`, so the existing slice processes all rows unless an explicit limit is requested. Verify the merged rows against `tovet.csv`, preferably using a unique input-row identifier rather than just counts.

---

### 20. Medium — The vetter loses candidate identity and can overwrite plots

**File:** `tools/analysis/vet_periodic.py:6,217–218,524–533`; `tools/kbonus/pilot_summary.py:97–115`

Despite the documented promise that other CSV columns are carried through, the vetter constructs a new output dictionary containing only selected fields. The pilot search pass, Gaia ID, MES, classification and other provenance are lost. The name `pass` is also reused for the vetting decision.

Plots are named by KIC and period rounded to four decimal places.

**Concrete case:** The same source has detections on passes 1 and 2 at 12.34561 and 12.34563 d. Both plots are written as the same PNG. If the detections have identical reported ephemerides, the metrics no longer identify which search pass produced which decision. Error rows lose even the epoch and duration.

**Smallest fix:** Assign a stable input-row ID before splitting. Carry it through every output path, including errors, and include it in the PNG filename. Preserve original columns, renaming the input `pass` to `search_pass` before assigning the vetting verdict.

---

### 21. Medium — Fetch and per-candidate processing failures can still produce a successful batch exit

**File:** `tools/kbonus/vet_pilot.sh:8–9,37–40,56–63,79–84`; `tools/analysis/vet_periodic.py:524–534`

The wrapper records failed fetches but initializes `RC=0` afterwards. Individual vetting exceptions are converted to `pass=0` rows without making the Python worker exit unsuccessfully.

**Concrete case:** Every source download fails. All rows are removed, the script reports “no candidates to vet,” and exits 0. A scheduler can mark the batch complete even though no scientific vetting occurred.

Similarly, an exception in a plotting call discards an otherwise successfully calculated verdict and replaces it with a generic error row.

**Smallest fix:** Initialize the return status from the fetch-failure count, propagate per-row processing errors to an aggregate worker status, and distinguish processing errors from scientific failures. Handle plotting exceptions separately so they do not destroy the calculated metrics.

---

### 22. Medium — Reusing an output directory can present old results as current results

**File:** `tools/kbonus/vet_pilot.sh:12,26,59–80`

The final output directory is not cleared or versioned. In the zero-candidate branch only `vet.log` is truncated; existing `vet/metrics.csv` and PNGs remain. Failed workers can also leave old worker outputs available to the merger on a subsequent invocation.

**Concrete case:** A successful run produces 40 candidates. A second run using the same output directory filters down to zero candidates. The second run exits successfully, but the old 40-row metrics file is still present.

**Smallest fix:** Create a fresh staging directory for each run and publish it only after successful completion. At minimum, remove stale worker outputs and write a header-only merged metrics file for a zero-row run.

## 4. Items requiring an external file or a targeted test

I would not call these confirmed bugs from the supplied code alone.

| File and lines | Unsettled question | Test that settles it |
|---|---|---|
| `kbonus_to_llc.py:83`; `vet_periodic.py:64,76` | Does the actual KBonus quarter `TIME` column contain BKJD, full BJD, or another relative time? The converter copies it unchanged and discards time-reference metadata. | Inspect a real quarter's `TIME`, `BJDREFI`, `BJDREFF`, `TIMEZERO`, `TIMESYS` and column units. Compare several matching `CADENCENO` values against a standard Kepler LLC. A BKJD of 150 must become 54982.5 MJD in the vetter. |
| `pilot_summary.py:78–81,98` | Is field 6 of the TPS `tce` record really MJD, and is field 3 really hours? The summary assumes both without conversion. | Compare a known injected epoch and duration against the exact text emitted by the search. For a 6 h injection at BKJD 150, expect duration 6 and epoch 54982.5 in the output CSV. |
| `vet_periodic.py:64,76,133,215` | Are imported `BKJD_TO_MJD` and `CAD` defined in days with the correct values? | Assert `BKJD_TO_MJD == 54832.5` and `CAD ≈ 0.020433` d. The imported definitions were not supplied. |
| `kbonus_to_llc.py:89,101–108`; `vet_periodic.py:200–205` | Does the search reject the same KBonus cadence-quality flags and invalid flux uncertainties as the vetter? The vetter requires `SAP_QUALITY == 0` but does not inspect flux errors. | Construct a quarter containing a flagged dip, a zero-error dip, and a clean dip. Compare the exact cadence indices retained by `export_tps.py` and the vetter. |
| `kbonus_to_llc.py:18,101–108`; `vet_periodic.py:70–82,200` | Q0 is deliberately written and excluded from the documented search range, but appears available to the vetter. Is the difference intentional? | Put the only third transit in Q0. Determine whether the project intends that event to establish `min_events` for a search that never saw it. |
| `vet_periodic.py:100–125` | Is `dest_quarter(q)` also the correct inverse mapping when looking up the source of a destination slot? | Give each quarter a distinct constant flux and compare the complete transformed sequence with `export_tps.py`. A non-self-inverse permutation requires an inverse mapping here. |

These are particularly important integration tests before relying on the false-alarm experiment.

## 5. Verified correct

The following portions are **verified correct by inspection**, subject to the external interfaces identified above.

| File and lines | Result |
|---|---|
| `pilot_summary.py:18,38` | **Verified correct:** BKJD to MJD is `2454833 − 2400000.5 = 54832.5` days. The addition has the correct sign. |
| `vet_periodic.py:196,207–211,299,393` | **Verified correct:** hours-to-days conversion, signed nearest-transit phase folding, full-cycle phase folding, and the phase-0.5 epoch shift. Negative time differences are handled correctly by the modulo expressions. |
| `vet_periodic.py:161–171` | **Verified correct:** the known-transit mask wraps correctly across period boundaries, and the period-ratio checks implement the harmonic set stated in the function's own docstring. |
| `pilot_summary.py:19,52–53` | **Verified correct:** the period matcher recognises unity, twice, half, three times and one-third periods with the stated nominal relative tolerance. The epoch bypass is a separate issue. |
| `vet_periodic.py:174–187` | **Verified correct:** the second coverage check counts finite detrended samples, not merely cadences present in the nominal window. Uncertainty scaling is proportional to `sqrt(nin/k)`. |
| `vet_periodic.py:222–229` | **Verified correct:** undefined or effectively zero primary noise produces `no-data` rather than infinite weights and a spurious pass. |
| `vet_periodic.py:230–237,281–288` | **Verified correct:** `e_raw = e` retains the unfloored errors because `np.hypot` creates a new array. The raw and clipped inverse-variance SNR formulas are dimensionally correct. |
| `vet_periodic.py:267–276,386–387` | **Verified correct:** iterative clipping recomputes the weighted mean, uses calibrated squared deviations, and passes the retained-event mask to the half-mission and season grouping functions. The seasonal-reference issue is separate. |
| `vet_periodic.py:232,308,338,345,461–471` | **Verified correct:** fractional flux to ppm, pixels to millipixels, and days to hours use the correct factors. |
| `vet_periodic.py:417–452` | **Verified correct:** the stated inequality directions for finite, unrounded metrics are implemented consistently, including negative antiphase versus positive half-period signals, the seasonal joint criterion, and the KBonus exemption from the SAP/PDC ratio check. |
| `vet_periodic.py:93–97` | **Verified correct:** for flux already divided by a nonzero quarter median, `2 − x` is the correct reflection about that median. |
| `kbonus_to_llc.py:53–56,69–72` | **Verified correct:** matching stitched flat flux and its error by cadence number avoids dependence on extension row order; unmatched cadences become NaN. This assumes unique cadence numbers in the stitched extension. |
| `kbonus_to_llc.py:75–81,106–108` | **Verified correct:** a missing or NaN `PSFFRAC` fails a positive gate; equality at the threshold passes. The good-quarter count excludes Q0 and requires finite positive flux and uncertainty. |
| `pilot_summary.py:43–49,91,109–115` | **Verified correct:** Gaia identifiers are preserved as strings rather than being converted through floating point; gzip CSV reading and CSV quoting are handled correctly. |
| `vet_pilot.sh:17–23,43–52` | **Verified correct:** the candidate filter implements `new`, search pass ≤3 and period <30 d. The CRC partition assigns every retained row to exactly one worker and keeps detections from the same source together. The downstream merging defects are separate. |

## Recommended order of repair

1. **Fix inversion and invalidate existing inverted caches.** Re-run the inverted control.
2. **Fix harmonic leakage and distinct-source coincidence counting.** Regenerate the pilot classifications before vetting.
3. **Fix primary/secondary overlap and clipped-event consistency.** Re-run the held-out planet and false-positive validation sets.
4. **Correct or temporarily downgrade the centroid veto** until its coordinate system and photometric depth are consistent.
5. **Make CSV processing lossless and auditable:** stable candidate IDs, fixed or unioned schemas, no implicit row limit, and checked batch completion.

The previously reported completeness and false-positive percentages are useful baselines, but they should not be carried forward unchanged after these selection-affecting fixes. None of the supplied listings contains MATLAB, Octave, C or CUDA code, so there is no basis in this particular review for a MATLAB-versus-Octave numerical discrepancy finding.
