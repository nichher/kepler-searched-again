## 1. Code bugs / wrong logic

**Time, phase, sign**
- **Time conversion is correct**: `read()` at line 54 returns `TIME + 54832.5`, i.e. BKJD→MJD; `t0` is MJD. `dur` is converted to days at line 123. No bug there.
- **Phase/in-transit selection is basically correct** (`diff_images`, lines 68–71): signed nearest phase in days, `ep=round((t-t0)/P)`, `inn=|dt|<0.35*dur`, `out=|dt|>dur`. Using `0.35*dur` is conservative and reduces SNR, but it is not wrong unless `dur` is not T14; the code cannot be sure from the table what `dur` means.
- **Difference sign is correct**: line 92 uses `Xi @ c - fl[ii]`, so a real flux drop gives positive `D`; `tpf_depth_ppm` at line 138 is therefore positive for a dip.

**Real code / logic problems**
- **`fit_single()` does not fix the Gaussian width**, despite the stated method. Lines 103–106 make `p[3]` a free parameter (`0.4–3.0 px`). For blended or bleed-contaminated difference images this can shift the fitted position and absorb multiple blobs. This affects `dip_offset_*`, `dip_to_*`, and hence `t_ok/n_ok`. The same function is also used for the 7×7 out-of-transit light-centre fit at lines 190–194.
- **“Capable neighbour” test uses target flux rather than total/aperture flux**: lines 201 and 224 use `S["flux"] >= depth * tg["flux"]`. If the search depth is relative to the aperture total containing several stars, the required lost flux is `depth * F_total`, not `depth * F_target`. For a bright neighbour or crowded stamp this can include neighbours that cannot make the dip (or, depending on normalisation, exclude the right ones). The `0.5*...*0.5` in line 201 is just redundant.
- **Gaia target identification is fragile**: lines 146–147 simply choose the nearest Gaia source to the input RA/Dec, with no separation/colour/proper-motion check. If the target is missing, faint, or has a close neighbour, the wrong star becomes `tgt`; then registration, `tg["flux"]`, `capable`, local masks and all verdicts refer to the wrong star. This is a plausible cause of some large `wcs_vs_light` rows.
- **Bootstrap is fragile for small event counts**: line 136 resamples only `n_events` events with replacement, 200 times; lines 182–188 use only 100 fits. `n_events` is 4–8 for several rows. There is no guard for `nev<~5`, no finite-sample correction, and no accounting for correlated systematics within an event. Bootstrap errors can therefore be badly underestimated/overestimated; `dip_offset_err_arcsec=0.13` with `sigma=30.1` (row 249571050) is suspiciously overconfident.
- **Clipping in `diff_images()` is not per-pixel robust**: line 89 flags a cadence if *any* pixel exceeds `4*r.std(0)`. That can discard good cadences because of one bad pixel; `r.std(0)` can also be zero for constant/dead pixels. The `if False` branch is dead. There is only one round of clipping and no per-pixel weighting.
- **Registration weighting is not inverse-variance**: line 157 uses `pix_ok / sqrt(O.max())`, a constant scalar per pixel, not noise/error weighting. Lines 159–162 force all Gaia G brightness ratios and one common shift/width/scale; this can be biased by crowding, saturation/bleed, or K2-vs-Gaia colour differences. The coarse grid and bounds in lines 169–171 only cover ±3–3.5 px; if campaign 11a roll error exceeds that, the fit can lock onto a wrong solution.
- **Global median subtraction for local SNR** (`local()`, lines 232–238) can leave a non-cancelling “+/-” residual around a bright star, especially if the roll displacement is comparable to the 1.5 px mask. It is not a proper local background subtraction.
- Minor: `KP[0]` is set inside the file loop at line 43, so for split campaigns it is the KEPMAG of the last file opened, not necessarily the selected half. Usually identical, but not guaranteed.
- The attribution fit (`attrib`, lines 202–207) is unweighted, includes a free constant, and is not used in the verdict. It can give negative or >100% `own_depth` (e.g. 232175483: 250.7%); those numbers are diagnostics, not reliable physical depths.

## 2. Is the verdict logic sound?

**Not fully.** The order in lines 257–270 is a reasonable heuristic, but it can give wrong verdicts in exactly the cases that matter:

- **`on_target` at line 263 ignores the dip position and `diff_snr`**: if `target_local_snr >= 5` and `best_nb_local_snr < 3`, it declares on-target even when `t_ok` is false. Row **228962330** illustrates the problem: `dip_to_target=13.2"`, nearest-to-dip is a neighbour, yet `target_local_snr=58.4` gives `on_target`. An experienced vetter would require the difference-image centroid/attribution to agree with the target, not just a local sum.
- **`off_target` at line 259 ignores `n_ok` and the Gaussian position**: it can call off-target from a local sum alone even if the fitted dip is not at that neighbour. Row **247111550** is the reverse inconsistency: `best_nb_local_snr=44` but `dip_to_capable_nb=12.37"` and nearest-to-dip is the target. The local blob may be real, but the automated position check does not confirm it.
- **`weak` at line 261 uses `max(lt, ln, diff_snr)`**: a high `diff_snr` with no local star signal falls through to unclear, while a local SNR >5 can prevent “weak” even when the global difference image is insignificant. “Weak” should be based on a well-defined detection statistic in a matched aperture, not the max of heterogeneous quantities.
- **Saturation is a hard override at line 257**. Saturation/bleed is important, but “saturated” is a data-quality flag, not a source attribution. A saturated target can still have an off-target dip; a saturated neighbour can produce bleed that mimics a target signal. The current code does not mask bleed columns, fit bleed, or use unsaturated wings.
- **Blended cases**: line 266 only declares blended when both local SNRs ≥3 and neither is >2× the other with a consistent position. For stars separated by ≲1–2 px (e.g. 249447551 at 1.4", 249716110 at 2.5", 224987201 at 1.5"), the 1.5 px local masks and the single-Gaussian fit are not independent. Such cases should almost always be “blended/ambiguous” unless a multi-star difference-image fit gives a significant attribution difference.
- The **3σ-or-2" consistency test** (lines 252–253) uses a radial approximation `err=hypot(ex,ey)/sqrt(2)` and a fixed 0.3 px registration term. For crowded/saturated stamps, 0.3 px is optimistic. The 2" absolute floor is also small compared with one K2 pixel (3.98"). Use campaign/star-dependent registration uncertainty and include the PSF width/centroid uncertainty.

What an experienced K2/Kepler DV vetter would change:
- Use the **difference-image multi-star fit / Δχ² attribution** as the primary evidence, and require the difference-image position to agree with the winning star.
- Keep saturation as a flag; inspect the bleed column and use **unsaturated pixels/columns**, or return “unclear/saturated” if bleed dominates.
- Treat close stars (<~2–3 px, i.e. <~8–12") as **blended** unless the attribution is decisive; use multi-Gaussian fits with PSF priors.
- Require **both** a significant global difference image and a significant local/matched-filter signal; use higher effective thresholds (often 5–7σ, with look-elsewhere and small-`n_events` penalties).
- Fix the capable-neighbour test to use total flux in the relevant aperture/dilution, and account for Gaia G vs K2 band and missing faint neighbours.
- Use more bootstrap realizations and a minimum event count; report confidence intervals rather than single bootstrap std.

## 3. Are the 5 weak / 7 saturated cases method-limited? How to improve SNR

**For the weak cases, yes, the method is likely a main limit.** The current difference image uses only out-of-transit cadences within ±1.5 d, a relatively rigid 8-term model, unweighted least squares, one global clipping round, only 0.35`dur` in-transit cadences, and 200 bootstrap draws. That throws away much of the K2 baseline and does not optimally remove roll systematics. For the saturated stars, the physical saturation/bleed is also a limit; better regression helps the unsaturated wings but cannot fully recover a heavily saturated core.

Most effective practical improvement:
- Use **per-pixel regression on the spacecraft pointing (`POS_CORR1/2` if present in the TPF; otherwise the stamp centroid)** over **all out-of-transit cadences**, with a **local polynomial in time around each event** and cross terms between time and pointing.
- Weight by inverse variance (`FLUX_ERR` or Poisson/read-noise estimate), clip **per pixel**, and mask saturated/bleed pixels rather than treating the whole stamp uniformly.
- Use a matched transit model/weights instead of a hard `<0.35*dur` cut where possible.

A sketch that fits the existing script:

```python
# In read(): also return POS_CORR1/POS_CORR2 if present, else None.

def diff_images(t, fl, P, t0, dur_d, pos1=None, pos2=None):
    ...
    if pos1 is None:
        cx, cy = centroids(fl)
    else:
        cx, cy = pos1, pos2
    ...
    for e in np.unique(ep[inn]):
        ii = np.where(inn & (ep == e))[0]
        tc = t[ii].mean()
        oo = np.where(out & (np.abs(t - tc) < 2.0))[0]   # or all OOT with local time poly
        if len(oo) < 30: continue

        u = cx[oo + ...] - np.mean(cx[oo])  # careful: need values for both oo and ii
        # Build design separately for oo/ii:
        def design(k):
            w = t[k] - tc
            u = cx[k] - cx[oo].mean()
            v = cy[k] - cy[oo].mean()
            return np.column_stack([
                1.0, w, w**2, w**3,
                u, v, u*u, v*v, u*v,
                w*u, w*v
            ])

        Xo, Xi = design(oo), design(ii)
        Y = fl[oo].reshape(len(oo), -1)

        # Per-pixel robust clipping, not .any(1)
        good = np.ones(len(oo), bool)
        for _ in range(2):
            c = np.linalg.lstsq(Xo[good], Y[good], rcond=None)[0]
            r = Y - Xo @ c
            med = np.median(r[good], axis=0)
            mad = 1.4826 * np.median(np.abs(r[good] - med), axis=0) + 1.0
            good = (np.abs(r - med) < 4.0 * mad).all(axis=1)  # or per-pixel weights
            if good.sum() < 25: break

        c = np.linalg.lstsq(Xo[good], Y[good], rcond=None)[0]
        D = (Xi @ c - fl[ii].reshape(len(ii), -1)).mean(0).reshape(ny, nx)
        per_ev.append(D)
```

Also use `POS_CORR` rather than flux centroids when available, because centroids are biased by crowding/saturation and by the transit itself. For weak signals, averaging all usable transits with an inverse-variance matched filter is more useful than increasing the number of bootstrap draws.

## 4. Suspicious / inconsistent table rows

I cannot verify the true source from the TSV alone; these are internal inconsistencies that warrant checking the PNGs/light curves.

- **228962330 — very suspicious verdict.** `wcs_vs_light=10.24"`, `dip_to_target=13.2"`, `dip_to_capable_nb=3.13"`, `nearest_to_dip` is a neighbour, yet `target_local_snr=58.4` and verdict `on_target`. The Gaussian dip position is far from the target while the target local sum is huge. Suggests either wrong Gaia target/registration, a bright neighbour pulling both the box fit and single-Gaussian fit, or a multi-blob difference image that `fit_single()` cannot represent. `on_target` from line 263 is not trustworthy here.
- **247111550 — inconsistency between local and Gaussian.** Prompt says neighbour 10" away has a clear positive blob and target only a +/- pair; table indeed has `best_nb_local_snr=44.0` vs `target_local_snr=0.3`, but the Gaussian fit is near the target (`dip_to_target=2.59"`, `dip_to_capable_nb=12.37"`, `nearest_to_dip=target`). This suggests the single-Gaussian difference-image fit is being pulled by a target residual/constant, not locating the real neighbour blob. The local off-target call may be right, but the position fields are misleading.
- **210888483 — difference image does not recover search signal.** `depth=1554 ppm` vs `tpf_depth=392.6 ppm`, `diff_snr=0.2`, both local SNRs <1, verdict weak. The difference image is essentially null; suggests wrong ephemeris/half selection, strong dilution/systematics, or a search false positive. Cannot tell which from the table.
- **218681147 — borderline and crowded/registration-suspect.** `depth=8871`, `tpf_depth=14320`, `wcs_vs_light=5.83"`, `dip_to_target=6.68"`, `dip_to_capable_nb=1.36"` (near a neighbour), but `diff_snr=4.6` and `best_nb_local_snr=3.5`, so verdict weak. Large WCS-vs-light offset and a dip near a capable neighbour suggest possible off-target/blend just below threshold; must inspect.
- **204192773 — high tpf depth but no significance.** `depth=905 ppm`, `tpf_depth=1749 ppm`, `diff_snr=0.3`. The mean difference aperture sum is large but bootstrap scatter is larger; likely systematics or very few usable events. Not a clean weak detection.
- **249571050 — overconfident localisation error.** `dip_offset_arcsec=3.86`, `dip_offset_err_arcsec=0.13`, `dip_offset_sigma=30.1`, with both local SNRs ~3–3.6 and verdict blended. A 0.13" bootstrap error with only 8 events is implausibly small relative to pixel/registration systematics; likely bootstrap underestimation.
- **Rows with `tpf_depth` far above `depth`:** e.g. 230575695 (7051 vs 3455), 232175483 (1659 vs 895), 246071434 (3724 vs 989), 210816335 (8531 vs 5683), 247085413 (6760 vs 4881), 215137287 (1126 vs 459), 224999193 (785 vs 458). Many are saturated or blended. This suggests aperture/dilution differences, bleed/saturation, or difference-image systematics; it is not automatically a false positive, but the two depths are not measuring the same thing.
- **`own_depth` >100% or negative**: 232175483 `own_depth=250.7%`, 224987201 `65.1%`, 240338884 `63.3%`, etc. These come from the unweighted linear attribution fit and usually indicate PSF/flux-ratio degeneracy or wrong registration, not a physical eclipse depth.
- **Close-pair rows** 249447551 (neighbour 1.4"), 249716110 (2.5"), 224987201 (1.5") and 249447551/249716110 blended are expected to be unresolvable with this single-Gaussian/local-mask method; “blended” is the honest verdict unless multi-star fitting is added.
- **Rows with `capable_nb` blank and `n_sources=1`** (246071434, 249833762, 210816335, 246276996, 247085413, 249390304) are only “no capable neighbour” as good as the Gaia list; a missing/faint neighbour cannot be excluded from the table alone.

Overall: the time/sign logic is mostly right, but the single free-width Gaussian, target-only “capable” denominator, fragile target Gaia match, small-event bootstrap, and verdict rules that ignore position/attribution in some branches can produce wrong verdicts. The table itself contains at least two clear position/local inconsistencies (228962330, 247111550) and several depth/SNR mismatches that should be inspected before trusting the automated labels.
