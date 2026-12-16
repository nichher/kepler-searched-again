1. **Bugs / wrong logic**

- **Time conversion is correct:** `read()` line 54, `t + 54832.5`, converts K2 `TIME` (BJD−2454833) to MJD; `t0` in `pix_in.tsv` is MJD. No 50000-day error — 2454833−2400000.5 = 54832.5.
- **Phase / sign:** `diff_images()` lines 68–71 use nearest-transit phase correctly; `inn = |dt|<0.35 dur` and `out = |dt|>dur`. `D = model − data` line 92 is positive for flux loss. Local `v` lines 233–238 is positive for lost flux. No sign bug. Minor: `ep = round((t-t0)/P)` and the modulo `dt` can disagree at the half-period boundary; use `floor` consistently.
- **Major logic inconsistency in verdict:** `ln` is taken from `loc[0][0]`, the *highest local-SNR capable neighbour* (lines 240, 255), but `n_ok` / `dip_to_capable_nb` uses `dn`, the *nearest capable neighbour to the Gaussian dip* (lines 248–253), and `nb_sep_px` uses `loc[0]` again (line 256). These can be different stars. EPIC 225133387 is an example where `capable_nb` and `best_nb_local` are different IDs. Fix by using one neighbour consistently, or evaluate PSF-amplitude likelihood per neighbour.
- **Bootstrap:** lines 136–139, 206, 232 resample **events equally**, not cadences/weights; with `n_events=4–5` the scatter is unreliable. `target_local_snr` is rounded at line 239 and that rounded value is used in the verdict at line 255; `ln` is unrounded. Minor but inconsistent. The bootstrap does not include systematic registration/PSF error; `dip_offset_sigma=30` in EPIC 249571050 is not credible.
- **Registration:** lines 154–176 fix Gaia brightness ratios, fit one shift/width/scale/background, and use `O` = median out-of-transit image. This is reasonable for clean stamps, but not for saturated/crowded stamps or when a bright neighbour dominates `O`. `tgt_G` is chosen as Gaia star nearest the input RA/Dec (lines 146–147), not by EPIC ID; a bright neighbour can be misidentified. `reg_chi2_ratio` is computed (line 176) but never used in the verdict. `wcs_vs_light_arcsec` (line 195) is also diagnostic only.
- **Capable-neighbour test:** line 224 (`S["flux"] >= depth * tg["flux"]`) implements the stated rule, and the `0.5*0.5` in line 201 cancels. But `depth` is from the light-curve search and `tg["flux"]` is the **whole-stamp registration flux**, not the aperture/observed difference flux. Better: compare a neighbour’s PSF-integrated flux to the observed difference amplitude, e.g. `tpf_depth_ppm * O[ap].sum()`, with aperture/PSF overlap. A neighbour outside the optimal aperture cannot produce the LC depth, while an in-aperture blend is diluted.
- **Centroid regression uses observed in-transit centroid:** `centroids(fl)` line 72 and `X(ii)` lines 82–84 use the in-transit centroid to predict the baseline. The transit itself shifts the stamp centroid, especially for off-target events. Use TPF `POS_CORR1/2` (or an out-of-transit-only smooth centroid evaluated at the transit time) rather than the observed in-transit centroid.
- **Saturation check:** lines 226–228 flag saturation anywhere in the stamp (`O.max()` and one column), not specifically the target/capable neighbour. Line 257 then overrides everything with `saturated`, so a clear off-target neighbour in a stamp containing any saturated star is suppressed. EPIC 232175483 has `target_local_snr=-3.9`, `best_nb_local_snr=7.0`, but is called `saturated`.
- **Single Gaussian fit:** `fit_single()` lines 100–107 is symmetric, fixed-width, free-background; saturated bleed columns are not Gaussian. Bootstrap failure sets `ex,ey=NaN` line 188; verdict comparisons then silently fail except for the 2″ clause. Need a systematic floor and a non-Gaussian/saturated mode.
- **No obvious sign/time/phase bug; the main wrong-verdict risks are the neighbour inconsistency, saturation override, saturated/crowded registration, and using contaminated in-transit centroids.**

2. **Verdict logic**

Not fully sound. An experienced K2/Kepler DV vetter would change:

- **Saturation:** do not make `saturated` an unconditional first verdict. Separate **target saturated** vs **neighbour saturated**, mask bleed columns, and still allow a clear off-target neighbour when the target is not the saturated source. For a saturated target, require the difference signal to be consistent with the target’s bleed column/PRF; otherwise report `saturated/unclear`.
- **Unresolved blends:** if target and capable neighbour are within ~1–2 px (K2 PSF ~0.5–1 px), local 1.5-px sums overlap; call `blended/unresolved`, not on/off. Current 3-px separation rule in line 259 is arbitrary; EPIC 215137287 has a 2.0-px neighbour with 18σ local SNR and is `blended`.
- **Thresholds:** local SNR ≥5 is marginal with many neighbours/trials; use a global false-alarm / multiple-neighbour correction and require consistent per-event detection. `max(lt, ln, diff_snr) < 5` line 261 mixes aperture and local SNR; a high `diff_snr` with no local peak is not a detection, and a high local SNR with low `diff_snr` needs explanation.
- **Errors:** add a systematic floor of at least ~0.3–0.5 px (and larger for crowded/saturated), not just bootstrap. 2″ is only 0.5 K2 pixel; `max(3σ, 2″)` is very permissive in crowded stamps.
- **Verdict should be based on PSF/PRF model comparison** (target-only vs neighbour-only vs sum), with flux ratios and covariance, rather than independent local sums and nearest-neighbour rules. Require `tpf_depth_ppm` to agree with `depth_ppm` within errors; large disagreement usually means aperture dilution, saturation, event scatter or a false signal.
- **Blended cases:** report a best model and confidence, but if both stars carry significant PSF amplitude and separation is unresolved, `blended` is correct. For saturated cases, use unsaturated PSF wings/bleed modelling; a Gaussian centroid is not trustworthy.

3. **Weak/saturated and raising difference-image SNR**

For the 5 `weak` rows, all have `diff_snr` 0.2–4.6; low difference-image SNR is clearly limiting in some, but EPIC 218681147 (depth 8871, tpf_depth 14320, diff_snr 4.6) and 204192773 (depth 905, tpf_depth 1749, diff_snr 0.3) show that event-to-event scatter/regression or a false/contaminated signal may also be limiting — cannot tell from the table alone. For the 7 `saturated` rows, saturation/bleed and the Gaussian model are the main limit, not just photon SNR.

Most effective for K2:
- Use TPF `POS_CORR1/2` directly, not the observed science centroid; predict the in-transit pointing from `POS_CORR`/smooth OOT centroid.
- Fit each pixel using **all out-of-transit cadences** with a smooth time basis (local spline/cubic per segment) plus POS_CORR polynomial and cross terms, robust clipping, and per-pixel inverse-variance weights.
- Combine events by inverse variance; use the full transit shape/matched filter rather than only central cadences if the ephemeris is good.
- Mask saturated pixels/bleed columns and fit unsaturated wings/PRF; do not let saturated pixels drive registration or the Gaussian centroid.

Sketch fitting the current script:
```python
# read(): also return pos1,pos2 from d["POS_CORR1"], d["POS_CORR2"] when present
# in diff_images(t, fl, p1, p2, P, t0, dur_d):
#   use p1,p2 (or OOT-only smoothed centroid evaluated at t) for regressors
def X(k, t, p1, p2, tref):
    w = t[k] - tref
    u = p1[k] - np.nanmedian(p1[out])
    v = p2[k] - np.nanmedian(p2[out])
    return np.column_stack([np.ones(len(k)), w, w*w, u, v, u*u, v*v, u*v, w*u, w*v])

# per pixel: robust weighted fit over OOT (use all OOT near event or all campaign with spline terms)
# sig2 = robust OOT variance per pixel; mask saturated/bleed pixels
# c_j = lstsq(Xo / sig[:,None], Yo / sig, rcond=None)  # or Huber/IRLS
# D_j = mean(Xi @ c_j - Y_in_j)
# combine per-event D by inverse variance; bootstrap events only after weighting
```
This is more important than increasing the bootstrap count.

4. **Suspicious table rows (from numbers alone)**

- **EPIC 228962330:** `wcs_vs_light=10.24″`, `dip_to_target=13.2″`, `dip_to_capable_nb=3.13″`, nearest neighbour, but `target_local_snr=58.4` vs neighbour `0.5`, verdict `on_target`. The higher local signal is at the target while the Gaussian dip is near the neighbour; with only 2 sources and a 10″ WCS/light mismatch, registration/target ID or multiple blobs are suspect. Needs image inspection.
- **EPIC 249571050:** `dip_offset_sigma=30.1` with `dip_offset=3.86″`, `dip_to_target=3.57″`, yet `nearest_to_dip=target`; `target_local=3.0`, neighbour `3.6`, `tpf_depth=3740` vs `depth=1951`. Very significant offset but no capable neighbour at the dip; the 30σ error is unrealistic and suggests systematic/PSF/registration error.
- **EPIC 215137287:** `best_nb_local_snr=18.4` at 8.0″ vs target `4.0`, `diff_snr=3.0`, `tpf_depth=1126` vs `depth=459`, verdict `blended` because 8.0″=2.0 px is below the 3-px rule. This looks like a possible off-target/unresolved case masked by the separation threshold.
- **EPIC 218681147:** `tpf_depth=14320` vs `depth=8871`, but `diff_snr=4.6`, `wcs_vs_light=5.83″`, `target_local=-1.7`, neighbour `3.5`, `weak`. Large WCS/light mismatch and high mean depth but low bootstrap SNR suggest event scatter/contamination.
- **EPIC 204192773:** `tpf_depth=1749` vs `depth=905` but `diff_snr=0.3`; weak. Mean positive aperture difference but enormous event-to-event scatter — needs per-event inspection.
- **EPIC 210888483:** `tpf_depth=392` vs `depth=1554` (0.25×), `diff_snr=0.2`, dip offset 11.6″; search depth is not present in the difference image.
- **EPIC 232175483:** saturated, `target_local=-3.9`, neighbour `7.0`, `wcs_vs_light=3.35″`, `reg_chi2_ratio=0.937`, `psf_sigma=1.18`; saturation override may hide an off-target signal and registration is poor.
- **EPIC 246276996:** `diff_snr=2.1` but `target_local=7.5`, `on_target`, `n_sources=1`; local vs aperture bootstrap disagree, and no neighbour check is possible.
- **EPIC 249541048:** `dip_offset_sigma=5.9` with only 4 events but `target_local=12.3`; systematic floor likely missing.
- Rows with `n_sources=1` (e.g. 246071434, 249833762, 210816335, 246276996, 249390304) cannot rule out off-stamp/absent-Gaia neighbours; `on_target` there means “no capable Gaia neighbour found”, not proof.
- Blended close pairs (249447551 1.4″, 249716110 2.5″, 224987201 1.5″, 225260744 ~3–4″) are expected to be unresolved; the low `target_share_snr` in several (e.g. −0.2, 0.1) shows the PSF decomposition cannot assign the dip.

Cannot tell from the table which of these are astrophysical blends vs code/registration failures; the difference images and per-event scatter are needed.
