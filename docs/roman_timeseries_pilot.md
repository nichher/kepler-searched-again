# Roman commissioning time-series pilot (programs 1043, 1054, 1055)

Date: 2026-12-18. Code: `tools/roman/ts/` on this branch. Data: the public Roman commissioning L4 per-exposure
source catalogues in the free AWS open-data bucket `s3://stpubdata/roman/public/` (no sign-in, no egress cost).
All compute ran in a 2-core cloud container (no paid or self-hosted machines). This page holds aggregate results
only; star-level candidate lists are kept privately.

## Method

**Reading the catalogues.** Each per-exposure catalogue is a parquet file (about 3-9 MB, 80 columns). We read
only the needed columns (RA/Dec of the PSF fit, PSF flux and error, 0.4" aperture flux, PSF flags) with HTTP
range requests (`rcat.py`, about 8 requests and 1.5-2 s per file, 24-32 threads). The parquet footer also holds
the detector footprint (`s_region`), start time, exposure time and pointing (`footers.py`), so target selection
needs one small request per file.

**Times.** Mid-exposure UTC to BJD_TDB with astropy, using a geocentric observer. Roman sits at L2, so the
barycentric correction is wrong by at most about 5 s. That is negligible here.

**Light curves.**
- Sources are cross-matched to a mid-sequence reference catalogue within 0.08" (0.12" for 1043 targets).
- Groups are built per detector, pointing and roll angle. The two 1055 blocks are 33 days apart and differ in
  roll by 33°, so a given detector sees different sky in each block, and each block is a separate group.
- The zero point is the median ratio of bright, well-covered stars. The brightest 5 are skipped because of
  saturation.
- A frame is rejected if fewer than 70% of the well-covered stars are matched, or if its zero point is a 6σ
  outlier. For 1043 we also reject frames whose bright-star ratio scatter is more than 3× the median, groups
  with fewer than 8 frames, and targets within 16 px of a detector edge.
- Detrending removes 3 PCA common-mode vectors per contiguous block (ts_det.py).
- For each star we keep the PSF or aperture photometry, whichever has the lower robust scatter. Aperture
  photometry wins for most bright stars: the PSF fluxes show percent-level excursions at F146 ≈ 17-19.

**Search (1054, 1055).**
- A single-event box scan runs on every light curve, with windows of 0.5, 1 and 2 h in time.
- 1055 groups (731 or 722 frames at 1.37-min cadence over 0.71-0.74 d) also get a box least squares (BLS)
  search, P = 0.08-0.35 d.
- Every search is repeated on the **flipped** light curve (brightenings become dips). The flipped results give
  the false-alarm rate for both the raw statistic and the full vetting chain.

**Vetting.** The same cuts are applied to real and flipped events:
- depth below 3% (deeper is EB-like and counted separately);
- odd/even and secondary-eclipse consistency (BLS only);
- duration/P;
- at least 2 transits (BLS);
- in-event centroid shift below 4σ;
- **same-time systematics**: the fraction of stars on the detector that are 3σ low during the event must not be
  more than 3× its median;
- **neighbour contamination**: no star within 3" may show a more significant dip at the same time.

**Known variables.** Events are cone-matched against Gaia DR3 variability classes (I/358/vclassre), Gaia DR3
eclipsing binaries (I/358/veb), VSX and OGLE-IV bulge eclipsing binaries (J/AcA/66/405) on VizieR. As a chance
control, the same positions are shifted 15" and matched again. VVV catalogues were not queried.

**Completeness.** Box transits (1 or 2 h; depth log-uniform in 0.05-10%; for 1055, P uniform in 0.1-0.35 d) are
injected into up to 1,500 real light curves per group. Each injection is recovered with the same scan, and
recovery means SNR ≥ 10 at the injected time.

## A. Program 1043: Kepler KOIs in 8 filters over 77 days

**Footprint.** 12,942 per-exposure catalogues (8 filters, 2026-09-20 to 2026-12-06). 88 KOIs on 78 hosts fall
inside the detector footprints: 49 false positives, 25 confirmed and 14 candidates. 80 KOIs (71 hosts) have
usable photometry, with a median of 413 frames per host across all filters. We read 11,381 catalogues for these
targets (`footers.py`, `sel_cats.py`, `fetch_reduce.py`, `an43.py`).

**Precision (robust rms per 60-66 s frame) for KOI hosts.** Field stars of the same brightness show the same
floor. We tested 0.2-1.6" apertures, Kron, segment and PSF fluxes, and none does better. So the limit is the
commissioning calibration plus photon noise, not the photometry choice. F146 saturates for most hosts.

| Kp | hosts | F062 | F087 | F106 | F129 | F146 | F158 | F184 | F213 |
|---|---|---|---|---|---|---|---|---|---|
| 12-14 | 14 | 5.9% | 5.6% | 5.7% | 4.8% | 1.7% | 3.5% | 1.9% | 1.2% |
| 14-15 | 7 | 4.5% | 2.8% | 2.6% | 1.6% | 9% | 1.9% | 0.44% | 0.57% |
| 15-16 | 21 | 1.7% | 0.72% | 0.53% | 0.49% | 3.3% | 0.48% | 0.37% | 0.54% |
| 16-18 | 27 | 1.2% | 0.72% | 0.67% | 0.47% | 1.5% | 0.46% | 0.67% | 0.73% |

**Predicted transit times.** We propagated the Kepler cumulative-table ephemerides from BKJD to BJD
(+2454833) over about 14 years (30 to 11,000 cycles, depending on period). The timing uncertainty is
σ_T = √(σ_T0² + (N σ_P)²).
- Median σ_T is 0.97 h (10th/25th/75th/90th percentiles: 0.03/0.31/1.9/4.9 h).
- 48% of KOIs have σ_T > 1 h and 18% have σ_T > 3 h.
- Only 35 of 80 KOIs have σ_T below a quarter of the transit duration, which is what a clean in/out split
  needs. For the rest, 2026 transit windows are essentially lost without a refreshed ephemeris (from TESS, or
  from Roman itself).

**Transits inside the 1043 windows.** 19 KOIs have exposures predicted in transit (central 80% of the
duration). Only 7 of these also have good timing.
- **Recovered:** one deep eclipsing-binary false positive, with a Kepler depth of 35%. The Roman mean
  in-transit depth is 11.7 ± 0.2% at the phases sampled (one eclipse, 30 frames). This independently confirms
  the false-positive disposition. **Correction (Dec 18, RM4 / MAI-2 job 19):** the chromaticity claim made
  here first (χ² across 8 filters, p ≈ 10⁻¹⁰⁵) is withdrawn. That test used white per-frame errors and
  out-of-transit points from other visits. With same-visit baselines, correlated-noise (block-mean) errors and
  a p-value calibrated on 14 shifted-ephemeris controls of the same star (`tools/roman/bulge/chrom.py`), the
  empirical p is 0.13: not significant. The filters are also taken at different times, so each samples a
  different eclipse phase, and a cross-filter χ² is confounded by the eclipse shape. No KOI in 1043 has a
  calibrated chromatic p < 0.05; with 14-40 controls per star the smallest reachable p is ~0.03-0.07.
- **Not measurable:** a second deep EB false positive (38%). All 33 of its in-transit frames fall in a single
  visit with no out-of-transit baseline. Normalising per visit and pointing makes the depth unrecoverable.
- **Inconclusive or consistent with Kepler:**
  - a 3%-deep false positive (one in-transit frame: 0.78 ± 0.29%);
  - a confirmed planet with a Kepler depth of 1,840 ppm (670 ± 745 ppm, consistent within 1.6σ).
- All other KOIs with in-window frames are shallower than the per-frame precision allows.
- **Chromatic outliers among planets and candidates:** none can be tested. No confirmed or candidate KOI
  transit was detected above 3σ in any filter.

**Ephemeris-matched false-positive family.** 27 KOI false positives in this sky area share P = 1.33255 d. All of
them phase with the bright Villanova eclipsing binary KIC 9899416 (Kp 10.0), which lies outside the 1043
footprint. Nine hosts have Roman photometry. Using the binary's ephemeris (σ_T ≈ 0.2 h), none of these hosts
shows an eclipse, at the 0.1-1% level. So none of them is itself a deep eclipsing binary, which fits
Kepler-side contamination. Their Kepler depths (37-590 ppm) are below what Roman can test here.

**Neighbour test ("which source varies").** Each KOI with good timing has every source within 12" measured at
the same in-transit frames. As a control we shifted the ephemeris to 40 other phases per KOI. The controls give
host |depth/σ| > 3 in 32% of cases and a neighbour above 5.7σ in 12%. The quoted per-frame errors therefore
underestimate the true scatter, because of saturation, sparse visits and variability. The best real neighbour
dips (5.7-5.8σ) fall inside the control distribution, so no off-target source is identified.

**Bottom line for 1043.** Commissioning-epoch precision (0.4-0.7% per frame for Kp 15-18) plus 14-year
ephemeris drift limit this test to deep (≳1-2%) eclipses with good timing. It works for those: one EB false
positive is recovered (its chromaticity is not significant once the errors are calibrated). Testing planet-depth KOIs needs refreshed ephemerides and
either the Roman-Kepler Legacy Survey cadence or difference imaging.

## B. Programs 1055 (crowded field near M13) and 1054 (early GBTDS, bulge)

### Data
- **1055.** 26,424 F146 catalogues: 18 detectors × 1,468 exposures of 66 s. They form two blocks of 731 and
  722 frames, each 0.71-0.74 d at 1.37-min cadence, on 2026-10-02 and 2026-11-04. The blocks differ in roll by
  33°, so they are separate groups. Result: 35 detector-blocks and 351,375 light curves (AB < 25.5; AB < 21.5
  for the October block of detector 2, the M13 core, for memory).
- **1054.** 4,860 F146 catalogues: 18 detectors × 270 exposures. Six pointings get 35 frames each, in bursts
  over about 5.2 h. The 10-frame revisits 13.8 d later fall at different pointings and are not used. Result:
  108 detector-pointings and 2.92 million light curves.
- A 14-day periodic search is therefore not possible in 1054: each star has one 5-hour window. The 1055 BLS
  is limited to P = 0.08-0.35 d. Longer periods appear as single events.

### Precision
Median robust rms per frame. The 1-h value is the rms of 1-h bins.

| F146 (AB) | 1055 per 66 s | 1055 per 1 h | 1054 per 66 s |
|---|---|---|---|
| 15.5-16 | 2,100 ppm | 370 ppm | 3,800 ppm |
| 16-17 | 2,700-3,800 ppm | 500-540 ppm | 4,000-4,900 ppm |
| 17-18 | 2,200-4,900 ppm | 390-880 ppm | 4,400-7,300 ppm |
| 18-20 | 5,100-6,500 ppm | 1,000-1,050 ppm | 11,000-11,800 ppm |
| 20-21 | 6,000-7,100 ppm | 1,100-1,170 ppm | 10,400-10,500 ppm |
| 22-23 | 13,000-18,000 ppm | 1,900-2,500 ppm | 17,000-23,000 ppm |

1055 bins down close to white noise. The bulge (1054) frames are about 2× noisier than 1055 at the same
magnitude because of crowding.

### False-alarm calibration
The table gives events passing all vetting cuts: real vs flipped.

| Search, threshold | 1055 all detectors | 1055 without the M13-core detectors 2 and 14 | 1054 |
|---|---|---|---|
| BLS, SNR ≥ 10 | 589 / 450 | 56 / 31 | n/a |
| BLS, SNR ≥ 15 | 114 / 75 | 9 / 6 | n/a |
| BLS, SNR ≥ 20 | 27 / 12 | 2 / 0 | n/a |
| single event, SNR ≥ 10 | 1,129 / 944 | 165 / 64 | 398 / 116 |
| single event, SNR ≥ 15 | 333 / 225 | 46 / 19 | 15 / 8 |
| single event, SNR ≥ 20 | 109 / 64 | 22 / 8 | 0 / 1 |

- The flipped light curves pass the same cuts nearly as often as the real ones. The detection statistic is
  dominated by non-Gaussian systematics (crowding, PSF and aperture jumps) rather than white noise.
- In the crowded M13 detectors the real/flipped ratio is close to 1 at every threshold. Elsewhere the
  excess of real events is about 25 BLS and about 100 single events at SNR ≥ 10, and about 14 single events at
  SNR ≥ 20.
- Deep (> 3%) EB-like dips at SNR ≥ 10: 1055 2,823 real vs 1,599 flipped; 1054 5,059 vs 1,089.
- Most frequent reasons for rejection at SNR ≥ 10:
  - BLS: odd/even mismatch and duration/period;
  - single events: depth > 3%, centroid shift, and same-time systematics.

### Completeness from injections
- 1055 (about 51,000 injections, single-event recovery at SNR ≥ 10):
  - by expected SNR: 29% at 8-10, 87% at 10-12, and over 99% above 12;
  - 1% transits lasting 1-2 h: 97% at F146 16, 58-65% at 18-20, 40% at 21, 8% at 22;
  - 3% transits: at least 92% to F146 21 and 41% at 23;
  - 0.3% transits: under 30% even at F146 16-17.
  - BLS recovers the period (or P/2, 2P) for 71-76% of injections with expected SNR > 10. The losses are
    aliases near the 0.35-d limit.
- 1054 (162,000 injections, bursty 35-frame windows): 3% dips are recovered 63-80% at F146 15-17 and 22-34% at
  18-21. 1% dips are recovered only 11-21% at 15-17.

### The 21 earlier >8σ dips (1055 detector 10)
- 11 are not reproduced (SNR < 5). They came from aperture-only photometry, mostly at AB > 21.
- 10 are reproduced (single-event SNR 9.5-18). Nine of them fail as eclipsing binaries or blends:
  - odd/even mismatch at 4-8σ;
  - secondary eclipse at 3.8-4.8σ;
  - depth > 3%;
  - in-transit centroid shift at 4.9-7σ;
  - in one case, a brighter star 2.2" away dips at 14σ.
- The tenth passes the single-event cuts, but its BLS odd/even is 6σ, so it is most likely an EB at twice the
  period.

### Known variables
- The top 53 unique vetted 1055 events (outside detectors 2 and 14, SNR ≥ 15) have no Gaia DR3 variable, VSX or
  OGLE counterpart.
- In 1054, the match rate of vetted events and of deep dips (8-9%) equals the chance rate at 15"-offset
  positions (8%; mostly VSX/Gaia LPVs, which are dense in the bulge).
- Deep 1054 dips are enriched in OGLE-IV eclipsing binaries: 5 of 150, against 0 of 120 at offset positions.
  Four of them match within 0.15", with 14-26% eclipses recovered. The pipeline therefore does recover known
  bulge EBs from 5-hour windows.

### Verdict
The commissioning time series do not yield a credible new transiting planet:
- Outside the M13 core, the real-over-flipped excess at high SNR is a few to about 15 events.
- These are single 1-2% dips lasting 2 h, or very short-period BLS signals at the edge of the period grid.
- They are consistent with EBs or variability and with residual systematics.

A short private list of leads, with diagnostics, is kept for follow-up when the GBTDS season data arrive. The
main value of this pilot is the tooling and the false-alarm and completeness calibration for season 1.

## What this means for the first bulge season (from Feb 12 2027)

**Measured throughput (2-core container, no paid compute).**

| Program | Catalogues read | Wall time | Per catalogue |
|---|---|---|---|
| 1043 | 11,381 | 21 min | about 9 per second |
| 1055 F146 | 26,424 | about 45 min | about 2.5 min per detector, including the search |
| 1054 F146 | 4,860 | about 10 min | about 30 s per detector |

Projected column reads cut the bytes transferred to roughly 10-20% of each catalogue. Memory, not CPU, is the
limit: crowded M13 or bulge detector groups need chunked processing to stay under 8 GB.

**Season 1 data volume.** Six fields × 18 detectors × about 8,500 F146 epochs is about 920k per-exposure
catalogues. At the rate measured here, that is about 28 h of reading on one small machine, or a few hours
across 6 free GitHub runners. The reads are free (AWS open data), roughly 1-3 TB of projected columns.

**Season 1 light curves and search.**
- Catalogue-level light curves to AB ≈ 22 number about 25-30k per detector-pointing, so about 3M for the
  season.
- One light curve of 8,500 epochs × (flux + 2 centroids) is about 0.1 MB in float32. A full detector-field
  needs 3-6 GB of RAM, which fits a free runner but not this container.
- CPU BLS over P = 0.2-36 d (about 27k trial periods, real plus flipped) costs about 30 s per star on CPU,
  roughly 25k CPU-hours for the season. That is too much for free runners.
- Our CUDA folding search costs about 1/8 of a Kepler star per star. Scaled from the Kepler runs, a season of
  about 3M catalogue light curves is about $30-60 on Vast. A first field-chip (about 30k stars) is a few
  dollars, or free on CPU if limited to P < 5 d.
- Any paid run needs the owner's approval first.

**Expected sensitivity.**
- Bulge catalogue photometry gives about 0.4% per 66 s frame at F146 ≈ 16-17 and about 1.1% at 18-21. This is
  worse than the 0.2% in the less crowded 1055 field.
- With about 8,500 epochs at 12.1-min cadence, a 1% transit lasting 2 h has about 10 points per transit, for
  SNR ≈ 8 per transit. Hot Jupiters and EBs around F146 < 20 stars are well within reach from the catalogues
  alone.
- Planets below about 4 R⊕ (depths of a few hundred ppm or less) need difference imaging or forced PSF
  photometry on a deep reference. The public prompt catalogues will not get there.
- It is not yet known whether per-exposure L4 catalogues will be released promptly for survey (non-
  commissioning) data. That is the gating item for an independent fast search ahead of the official July 2027
  candidate release.

**Recommended next steps.**
1. Build streaming, per-detector light-curve assembly with time-chunked storage, so a full season fits on free
   runners.
2. Add a forced-photometry or difference-imaging path for F146 > 20.
3. Port the flipped-light-curve false-alarm control and the same-time systematics test into the GPU search.
4. Refresh Kepler ephemerides (TESS) before attempting the chromatic KOI test again.

## Reproduce
- Footer scan: `ROMAN_INV=inventory.json python tools/roman/ts/footers.py 1043 . fh1043.json`. Keep only the
  `_wfiNN_fNNN_cat` names; the others are skycell coadds.
- 1043 targets: `sel_cats.py`, then `fetch_reduce.py 1043 sel.json targets.csv 40 400 red.npy`, then
  `A_SHIFTS=40 an43.py red.npy kois.csv - an43 targets.csv`.
- 1054 and 1055: `TS_INJ=1 TS_DIAG_SNR=7 ts_det.py PROG DET data/roman/l4_names_PROG_f146.txt out/PROG_DET` for
  DET = 1-18, then `anB.py out` and `xmatch_var.py`.
