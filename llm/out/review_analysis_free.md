## Review Findings

### Critical Severity

#### 1. Bootstrap errors ignore trend-fit uncertainty — underestimates centroid errors
**Files:** `diff_image.py` (lines 113–121), `diff_image_periodic.py` (lines 189–194)  
**Problem:** The bootstrap resamples only *in-transit* cadences while holding the per-pixel linear trend (fitted to out-of-transit data) fixed. The trend coefficients have uncertainty from finite out-of-transit cadences, which propagates to the in-transit model prediction. This is not captured. For a single transit with few out-of-transit points, the trend uncertainty can dominate the centroid error.  
**Impact:** `offset_from_target_sigma` and `cen_sig` are overstated; a background EB can appear consistent with the target.  
**Smallest fix:** In each bootstrap iteration, resample *both* in- and out-of-transit cadences (per transit for periodic) and re-fit the trend before computing the difference image. For `diff_image.py`, replace lines 115–119 with a joint resample of `out` and `inn` indices.

#### 2. Within-transit correlation ignored in stacked noise estimate
**File:** `diff_image_periodic.py`, line 171  
**Problem:** `sig = rows.std(0, ddof=1) / sqrt(len(rows))` treats every in-transit cadence across all transits as independent. But cadences from the *same transit* share the same trend fit, so their residuals are correlated. This underestimates `sig` (overestimates SNR, depth significance, and PSF-fit weights).  
**Impact:** Depth errors too small; combined centroid/PSF errors too small; false confidence in source position.  
**Smallest fix:** Compute per-transit mean difference first, then use the scatter of those means:
```python
per_transit_diff = np.array([q['rows'].mean(0) for q in qs])  # shape (n_quarters, n_pix)
diff = per_transit_diff.mean(0).reshape(shape)
sig = (per_transit_diff.std(0, ddof=1) / np.sqrt(len(qs))).reshape(shape)
```

#### 3. In/out window lengths mismatch docstring
**File:** `diff_image.py`, lines 85–86 (docstring line 8)  
**Problem:** Docstring claims “same total length”. In-transit window is `|t-t0| < 0.4·T14` (width 0.8·T14). Out-of-transit is `0.75·T14 < |t-t0| < 1.75·T14` (width 1.0·T14 per side, total 2.0·T14).  
**Impact:** Trend fit uses 2.5× more out-of-transit cadences than implied; not wrong but inconsistent.  
**Smallest fix:** Update docstring to match code, or change in-transit to `0.5·T14` and out to `0.75–1.25` and `1.25–1.75` to equalise lengths.

---

### High Severity

#### 4. PSF Gaussian normalised to infinite plane, not the fitting box
**File:** `diff_image_periodic.py`, line 120 (`_gauss_grid`)  
**Problem:** The Gaussian is normalised to unit integral over the infinite plane (`1/(2πs²)`), but the fit uses only the box pixels (aperture + 1 px margin). If the star is near the aperture edge, the box truncates the PSF, biasing the fitted position.  
**Impact:** PSF centroid biased for stars near aperture edge; could mimic or hide a background EB offset.  
**Smallest fix:** Normalise the Gaussian model to sum to 1 over the *box pixels used in the fit*:
```python
# In psf_fit, after G = _gauss_grid(...):
G = G / G.sum(1)[:, None]   # normalise each template to unit sum over the box
# Then num = (G * (ww * d)[None]).sum(1), den = (G * G * ww[None]).sum(1) still valid
```

#### 5. Centroid-shift error underestimates correlated noise
**File:** `vet_periodic.py`, lines 162–163  
**Problem:** `noise_per_window` computes scatter of non-overlapping `n`-cadence chunks (MAD). For centroids, systematics (thermal drifts, pointing jitter) produce correlated noise on timescales longer than the transit. The per-transit shift error `ecen = en * sqrt(nin/k) / sqrt(n_tr)` assumes independence between transits.  
**Impact:** `cen_sig` inflated; background EBs may not be flagged by centroid test.  
**Smallest fix:** Bootstrap the per-transit centroid shifts (resample transits with replacement) to get a robust error on the mean shift, replacing the analytic `ecen`.

#### 6. Odd/even test uses transit-number parity, not phase
**File:** `vet_periodic.py`, lines 90, 131  
**Problem:** `epn = round((t - ep)/P)` assigns transit numbers relative to the input epoch. If the epoch is slightly offset from a true transit centre (common for BLS outputs), odd/even grouping mixes phases, diluting the test.  
**Impact:** False-negative odd/even for EBs at 2× the period when the period is slightly wrong.  
**Smallest fix:** Phase-fold and split by phase: `odd = (phase < 0.5)` where `phase = ((t - ep)/P) % 1`, instead of using `epn % 2`.

---

### Medium Severity

#### 7. Group combination ignores east–north covariance
**File:** `diff_image_periodic.py`, lines 213–229 (`combine`)  
**Problem:** Inverse-variance weights east and north independently, but bootstrap samples give correlated (east, north) pairs. Ignoring covariance gives suboptimal weights and incorrect combined errors.  
**Smallest fix:** Compute 2×2 covariance from bootstrap for each group, then combine with inverse-covariance weighting:
```python
C = np.cov(bs.T)  # 2x2 for each group
C_inv = np.linalg.inv(C)
# Combined estimate: (sum C_inv @ x) / (sum C_inv), covariance = inv(sum C_inv)
```

#### 8. Depth error omits out-of-transit image noise
**File:** `diff_image_periodic.py`, line 198  
**Problem:** `depth_err_ppm = 1e6 * sqrt(sum(sig[inap]²)) / img2[inap].sum()` ignores uncertainty in `img2` (the out-of-transit image).  
**Smallest fix:** Propagate both:
```python
sig_img = np.sqrt((np.array([q['img'] for q in qs]).var(0, ddof=1) / len(qs)).reshape(shape))
depth_var = (sig[inap]**2).sum() + (depth * 1e-6)**2 * (sig_img[inap]**2).sum()
depth_err_ppm = 1e6 * np.sqrt(depth_var) / img2[inap].sum()
```

#### 9. `gap_period_min` is conservative (by design)
**File:** `stellar_density.py`, lines 407–410  
**Problem:** A transit is “seen” if its centre falls within `T14/2` of any cadence. Partial transits (e.g., only ingress in a gap) could still be detected, so the true minimum period may be smaller.  
**Impact:** `p_gap_min` may exclude valid periods; flagged in docstring but worth emphasising.  
**Test to settle:** Inject transits at decreasing periods into a real gapped light curve; find the period where recovery drops below 50% and compare to `p_gap_min`.

#### 10. Shape test uses fixed 0.25·dur threshold
**File:** `vet_periodic.py`, line 152  
**Problem:** Central half `|ph| < 0.25·dur` vs outer half is arbitrary; for a grazing (V-shaped) transit the “central” region is not flat. If the input duration is wrong, the split is wrong.  
**Smallest fix:** Fit a trapezoid model (or use the ingress/egress duration from a Mandel-Agol fit) and define shape as `(ingress+egress)/total` or similar model-based metric.

#### 11. Single-transit centroid biased for weak signals (no PSF fallback)
**File:** `diff_image.py`, lines 105–106  
**Problem:** Flux-weighted centroid of *positive* difference pixels is biased toward the box centre when SNR is low (noise adds only positive fluctuations). `diff_image_periodic.py` mitigates this with a PSF fit, but `diff_image.py` has no such option.  
**Impact:** A background EB in a low-SNR single transit can appear centred on the target.  
**Smallest fix:** Add a PSF-fit method to `diff_image.py` (borrow from `diff_image_periodic.py`), or at least flag `peak_snr < 5` as “centroid unreliable”.

#### 12. `max_frac` uses signed SNR²
**File:** `vet_periodic.py`, line 129  
**Problem:** `s2 = w * d * abs(d)` gives negative contribution for a negative-depth (brightening) transit, which is not the intent of “largest share of total depth SNR²”.  
**Smallest fix:** Use unsigned: `s2 = w * d**2`.

---

### Low Severity

#### 13. `np.nan_to_num` on full pixel array in trend fit
**Files:** `diff_image.py` line 92, `diff_image_periodic.py` line 77  
**Problem:** Non-aperture pixels are often NaN in Kepler TPFs; `nan_to_num` replaces them with 0 and fits a trend to zeros. The coefficients for those pixels are never used, so it’s harmless but wasteful and confusing.  
**Smallest fit:** Mask to aperture pixels before fitting: `F_ap = F[:, inap_flat]` where `inap_flat = inap.ravel()`.

#### 14. TESS background annulus may include neighbours
**File:** `tess_single.py`, line 64 (`bk = r > 4`)  
**Problem:** In crowded fields, pixels beyond 4 px (84″) can contain other stars; median background is overestimated → flux and depth underestimated.  
**Smallest fix:** Use sigma-clipped median or a larger inner radius for the background annulus.

#### 15. `duration_flag` thresholds (0.15, 1.5) are heuristic
**File:** `stellar_density.py`, lines 558–561  
**Problem:** No statistical basis given; 0.15 ≈ `b ≈ 0.99(1+k)`, 1.5 ≈ 50% longer than central transit.  
**Smallest fix:** Document the physical motivation or make thresholds configurable via arguments.

---

### Verified Correct

| Item | Location | Why it’s right |
|------|----------|----------------|
| Kepler BKJD → MJD conversion | `diff_image.py:50,81`, `diff_image_periodic.py:81`, `vet_periodic.py:42` | `BKJD_TO_MJD = 2454833.0 - 2400000.5 = 54832.5` (from `vet_events`); consistent across files. |
| TESS BTJD → MJD conversion | `tess_single.py:29,69` | `BTJD_TO_MJD = 2457000.0 - 2400000.5 = 56999.5`; correct. |
| T14 formula with (1+k) term | `stellar_density.py:308–343` | Exact geometric form: `a/R* = (GρP²/3π)¹
