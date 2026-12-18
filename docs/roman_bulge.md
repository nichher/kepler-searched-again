# Roman Galactic Bulge Time Domain Survey: transit pipeline (RM4)

Date: 2026-12-18. Code: `tools/roman/bulge/` on branch `roman-pilot`. Tests: `tests/py/test_roman_bulge.py`.
Smoke-test workflow: `.github/workflows/roman-bulge-smoke.yml` (free GitHub runner, public data, no spend).
This page holds aggregate results only. Star-level outputs (positions, events) stay local.

Goal: be ready for the first GBTDS season (expected to start around 12 Feb 2027). The pipeline runs pixels to
vetted events: PSF photometry on Roman WFI cutout time series → light curves at ~12-15 min cadence → our transit
search (the repo's kfold fold) → flipped-light-curve false-alarm control and pixel-level injection recovery →
vetting with identical cuts for real and flipped events.

## Pipeline

| Step | File | What it does |
|---|---|---|
| Range reads | `ts/httprange.py` | Every HTTP range response is checked: status 206 (or 200 covering the request), Content-Range start/end/total match the request, total size unchanged between calls, exact byte count. Transient errors are retried. Inconsistent responses are errors. |
| Cutouts | `bulge/asdf_cut.py`, `bulge/fetch_series.py` | Row bands of public L2 `*_cal.asdf` files (data, err, dq). The reader uses the ASDF block index and hops lz4 chunks, so a 256x256 cutout costs ~17.7 MB instead of the 331 MB file. The result is bit-identical to `asdf.open` on the whole file (checked on real data and in the tests). Adds BJD_TDB mid-exposure times and the L2 catalogue rows inside the box. |
| Photometry | `bulge/psfphot.py` | Stars are detected on the stacked reference, then on the residual of a PSF fit to it (twice). Saturated cores are kept as masked blobs. A 4x oversampled empirical PSF is built from up to 150 bright, moderately isolated stars over all frames. Every frame gets a simultaneous weighted fit of all stars plus a bilinear background. Star positions are refined with all frames (Gauss-Newton), and frame shifts are refined from the model residuals. For a fixed GBTDS pointing, `FixedSolver` builds and LU-factorises the design matrix once per cutout, so each frame needs one product and one triangular solve. |
| (alt.) Difference imaging | `bulge/diffphot.py` | Bramich delta-basis kernel on frames resampled to a reference. Kept for comparison. On the dithered, undersampled F146 commissioning frames the resampling residuals dominate, so PSF photometry is the default. |
| Light curves | `bulge/lc.py` | Normalise, remove the ensemble common mode (median of the quieter half of the stars), and detrend with a 1-day running median per segment. Series shorter than the window get a robust line, and series shorter than 4x the longest trial duration get a constant only. Per-point σ is the empirical robust scatter, never the formal error. β(L) is a time-averaging correlated-noise factor on the trial duration's own scale. |
| Search | `bulge/search.py` | TPS-style box single-event statistic on a uniform cadence grid: C = Σ w·(1−f)/β, N = Σ w. The fold over periods is `src/kfold.c` `kf_fold_periods` (NASA fold semantics, validated in gates 1-3), called through ctypes from `build/libkfold.so` (`make roman-kfold-lib`). Without the library, a numpy fold with the same int64 fixed-point positions is used, and the two agree to float32 precision (test). Period grid is geometric (phase drift ≤ D/4 over the baseline). Default durations are 1-9 h and periods 0.5 d to half the season. Single-event scan always; the fold runs when the baseline allows two transits. |
| Flipped control | `bulge/search.py` | The fold's minimum MES (and minimum SES) is exactly the statistic of the flipped light curve 2 − f on the same grid, durations and weights. Real and flipped are symmetric by construction (test). |
| Injections | `bulge/pipeline.py` | Box transits are subtracted from the pixels (PSF-shaped, scaled by the star's flux) of well-separated stars. Photometry and cleaning are rerun with the same star list. "Expected SNR" is the search's own statistic on the noise-free model, after the same normalisation and detrending, with the star's own weights, gaps and β (`search.mes_at`). |
| Vetting | `bulge/vet.py` | Identical cuts for real and flipped events. The flipped event is vetted on the flipped light curves of the star and of its neighbours. |
| Cost | `bulge/cost.py`, `bulge/bench.py` | Season cost and time estimate from measured throughput. It spends nothing. |

### Vetting cuts (the values in `vet.py`)

Single events:
- SES ≥ threshold (default 7).
- 0 < depth ≤ 0.05. Deeper events go to a separate EB list, since a planet on an M dwarf can be deeper.
- At least 3 points inside the event window.
- One point carries < 60% of the in-event weighted deficit.
- Common-mode check: the fraction of all stars in the cutout with SES > 3 in the event window must be
  ≤ max(3 × its median over the series, 0.01). This is the floor the pilot used without documenting it.
- No star within 3 px has a simultaneous dip (SES > 3) with a larger absolute flux loss.

Periodic events add:
- At least 2 transits with data.
- Brightest single transit's SES ≤ 0.8 × MES.
- Odd/even depth difference ≤ 3σ, with β-inflated errors.
- No secondary at phase 0.5 with SES > 3.
- Duration ≤ 0.1 × period.

## MAI-2 job 19 findings: what was fixed

1. **Chromatic p-values overstated (white-noise errors).** Fixed in `bulge/chrom.py`. `ts/an43.py` now uses it.
   - Depths use out-of-transit points from the same visits as the in-transit points.
   - Errors come from the scatter of n_in-point block means (correlated noise).
   - The χ² is calibrated on shifted-ephemeris controls of the same star. Each filter's error is raised to at least the control scatter, and the reported p-value is the empirical fraction of controls with a χ² at least as large.
   - Test: on a correlated null with visit offsets, the old white-error test rejects at p < 0.01 in > 25% of trials. The calibrated test stays near its nominal rate (< 12% at p < 0.05).
   - Effect on the 1043 eclipsing-binary false positive: the eclipse is still clearly recovered. Its "chromatic, p ≈ 10⁻¹⁰⁵" result is withdrawn: the calibrated p is 0.13 from 14 controls. The filters are taken at different times and sample different eclipse phases. No 1043 KOI has a calibrated chromatic p < 0.05, and with 14-40 controls per star the smallest reachable p is ~0.03-0.07. `docs/roman_timeseries_pilot.md` is corrected.
2. **Host match could pick a brighter neighbour.** Fixed in `bulge/match.py`. The match is now the nearest source within the radius, optionally restricted to the expected magnitude. A match is flagged ambiguous when a comparable source sits within 0.15″ of the matched separation, and ambiguous matches are dropped in `an43.py`. 71 of the previous 80 1043 hosts keep photometry. Covered by tests.
3. **Range reader unchecked.** Fixed in `ts/httprange.py`, used by `rcat.py` and `asdf_cut.py`. Tests cover a wrong range, a short body, a missing or unknown total, a status error, a size change, 200 whole-object responses and suffix ranges.
4. **Catalogue per-frame errors unused / formal errors too small.** The new pipeline never uses formal errors as the noise. On the 1054 cutout, formal/empirical = 0.16-0.32: formal errors are 3-6x too small. σ is the empirical scatter, scaled frame-by-frame by the formal error's variation.
5. **Injection SNR ≠ detection SNR.** Fixed. The expected SNR is `search.mes_at` on the noise-free model through the same normalisation, detrending, grid, gaps and β. Completeness is binned on the statistic that is thresholded. Covered by tests (gaps and β lower the expectation, and the measured value equals the expected one for a noise-free model).
6. **Vetting prose ≠ code.** The cuts above are the `vet.py` constants, including the 0.01 common-mode floor.

## End-to-end run on public Roman data

**Data.** Program 1054 (early GBTDS commissioning), detector WFI10, one pointing group: 35 F146 frames of 66 s
over 5.4 h, in bursts of 5 frames every ~47 min, with dithers of a few pixels. Cutout 256x256 px (28″x28″).
The file list is in `data/roman/l2_1054_wfi10_g1.txt`. The baseline is 5.4 h, so only the single-event scan
applies. The fold is exercised on synthetic 72-day seasons in the tests and in the benchmark.

**Photometry.**
- The pipeline finds 3,674 stars. The L2 catalogue lists ~120 sources per frame in this crowded field: it misses saturated stars and adds detections in bright-star halos. 3,333 stars have usable light curves (unsaturated, ≥ 70% frames).
- Robust rms per 66-s frame for the brightest unsaturated stars is 1.3-1.4%. That matches aperture photometry (1.3-1.4%) and the L2 catalogue's own PSF fluxes (1.5%) for the same stars.
- Even frames at the same dither position, 0.06 px apart, differ by ~1.5%. This is a commissioning-data floor (undersampled F146 plus intrapixel response and dithers), not the photometry method. GBTDS keeps a fixed pointing through a season, which should remove most of it.

| flux quantile | n | rms per frame | formal / empirical |
|---|---|---|---|
| faintest 25% | 833 | 13.6% | 0.32 |
| 25-50% | 833 | 6.2% | 0.28 |
| 50-75% | 833 | 4.1% | 0.24 |
| 75-90% | 500 | 3.1% | 0.20 |
| 90-99% | 300 | 2.3% | 0.17 |
| top 1% | 33 | 1.4-1.5% | 0.16-0.17 |

**Search and control (single events, 0.5-2 h boxes).**

| | SES ≥ 7 | SES ≥ 8 |
|---|---|---|
| Raw, real / flipped | 2 / 1 | 0 / 0 |
| After vetting, real / flipped | 0 / 0 | 0 / 0 |

Both real events at SES ≥ 7 are deeper than 5% (EB-like). One of them also fails the one-point cut and the
other the common-mode cut. The flipped event is also deeper than 5%. Nothing survives. That is the expected outcome for 5.4 h of commissioning data.

**Pixel-level injection recovery.** 297 stars, 0.5-1 h boxes, recovery means SES ≥ 7 at the injected time.

| expected SNR | n | recovered | median measured / expected |
|---|---|---|---|
| < 4 | 183 | 1% | n/a |
| 4-7 | 61 | 13% | 0.86 |
| 7-10 | 33 | 39% | 0.90 |
| ≥ 10 | 20 | 70% | 0.95 |

Measured/expected near 0.9-0.95 shows the expected SNR is now on the detection statistic's scale (finding 5).
The remaining loss comes from three things: the non-Gaussian 1.4% frame floor, the bursty 5-frame cadence
(boxes rarely hold many points), and baseline normalisation over only 35 frames. Completeness on GBTDS
cadence has to be re-measured on season data.

**Runtime (2-core container).** Full dithered photometry takes ~5 min for 35 frames x 3,674 stars. The search
and vetting of 3,333 stars take a few minutes, and the injection rerun takes another ~5 min.

## Season cost and time estimate (no spend)

These rates were measured single-threaded in this container (`bench.py`; the CI workflow prints the same
numbers):
- Search: 0.71-0.74 core-s per light curve for a 72-d season (8,145 points at 12.1 min; similar at 15 min), with 7 durations (1-9 h) and periods 0.5-36 d, folded by `libkfold`.
- Fixed-pointing photometry: 2.4 µs per star-frame, plus ~1 s setup per 256x256 cutout.

`cost.py` assumptions: Vast interruptible machines at $0.15-0.25/h with 16 cores, 200-400 Mbit/s, $1-3/TB
host bandwidth, 1.5x overhead (Python, preemption reruns, vetting), and 5% extra searches for injections. The
flipped control costs nothing extra (same fold).

| Scenario (~3M light curves, one 72-d season at 12.1 min) | download | core-h | cost | wall time on 10 machines |
|---|---|---|---|---|
| Catalogue mode: L4 per-exposure catalogues, projected column reads, 126 detector-pointings x 8,570 epochs | ~1.1 TB | ~1,080 | **$11-20** | ~7 h |
| Pixel mode: this pipeline's PSF photometry; 3M stars ≈ 4 full detectors of bulge sky (~0.94M stars per detector), full L2 files | ~11 TB | ~1,050 | **$21-66** (bandwidth-bound at 200 Mbit/s and $3/TB) | 7-13 h |
| For scale: pixel mode on the whole survey (~1.2x10⁸ stars, 128 detectors) | ~360 TB | ~42,000 | ~$750+ | ~11 days |

The search dominates the compute. A GPU fold (`kfold_cuda`) or a coarser phase-drift tolerance (q = 0.5)
would roughly halve it. This is consistent with the task-list figure of ~$30-60 for a season of ~3M light curves.

## Open issues

- **GBTDS data products.** It is not yet known whether per-exposure L4 catalogues, or only L2 images, will be
  public within days. Catalogue mode is ~3x cheaper but inherits the catalogue's incompleteness in crowded fields
  (~30x fewer sources than our detection on the 1054 cutout).
- **Precision floor.** The ~1.4% frame-to-frame floor in 1054 has to be re-measured on fixed-pointing season data
  before completeness numbers mean anything.
- **PSF variation.** The ePSF is one per cutout (256x256). Full detectors need a spatially varying PSF (a grid of
  ePSFs). That is not implemented yet.
- **Photometry speed.** The dithered (commissioning) photometry refits everything per frame (~0.8 s per frame
  per cutout). Production should use `FixedSolver` (8.5-40 ms per frame), which assumes no dithers within a
  season. Its linearised shift handles jitter of ≲ 0.1 px only.
- **Centroid test.** There is no difference-image centroid test yet. The 3-px neighbour light-loss test covers
  blends between detected stars, not undetected ones.
- **β on bursty cadences.** β cannot be measured on the trial duration's own scale. The largest measurable scale
  is used, which is a lower bound.
- **Multi-filter.** The F087/F213 visits (every ~12 h in GBTDS) are not used yet. `chrom.py` is ready for a
  per-event depth-ratio test once controls exist.
- **CI.** The smoke workflow fetches ~190 MB from MAST's public bucket on each run.
