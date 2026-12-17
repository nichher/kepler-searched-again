# FREEZE: what the 10,000-star pilot and later stages run, and how they will be judged

Written 2026-12-13, before any pilot result exists. Changes after this point are listed at the end
with their date and reason; results are reported against the plan below, not a plan chosen later.

## Code and data
- This repository at the commit that adds this file, or a later commit listed under "Changes".
  Every pod records the commit it runs (`KR_COMMIT` in its run log; `commit` column of
  `ledger.csv` on branch `pilot-results`).
- NASA kepler-pipeline at f58b21df2c82969d8bd3e26a269bd7f5b9a770e1, run unmodified under GNU Octave
  8.4 (Ubuntu 24.04 packages, with the statistics and signal packages), except: the fill_outliers
  argument fix, the shims listed in the Makefile, and two C mex files (`fill_short_gaps`,
  `identify_astrophysical_events`) that are bit-identical to NASA's m-files, including their use of
  the random number generators (checked on every pod before it searches).
- Light curves: MAST Kepler long-cadence files (PDCSAP flux, the final DR25 processing), cadences
  1105-72531 (Q1-Q17), every file's KEPLERID checked.
- Star lists (branch `data`, seed 20261213): `data/lists/pilot10k.txt` (10,000 random DR25 targets;
  860 host 1,696 DR25 TCEs). Later stages draw further stars from the same shuffled order.

## Pipeline (v2)
1. NASA TPS m-files through quarter stitching and the first trial duration's positive-outlier
   haircut (`tests/octave/pilot/stitch_dump.m`).
2. `tools/kr_search.cu`: NASA's wavelet whitening (C port, `src/whiten.c`), pixel-dropout and flare
   statistics, de-emphasis weights, GPU fold (`src/kfold_cuda.cu`) over DR25's period grid for the
   14 DR25 durations, then repeated search passes.
3. DR25 parameters: durations {1.5, 2, 2.5, 3, 3.5, 4.5, 5, 6, 7.5, 9, 10.5, 12, 12.5, 15} h,
   super-resolution 3, rho 0.95, minSesInMesCount 3, detection threshold 7.1 sigma,
   pixelSensitivityDropoutThreshold 1e6, de-emphasis 12 cadences after tweaks and 2 days after
   safe modes (the full list is in `stitch_dump.m`'s meta output).
4. Search passes: after a detection with MES >= 7.1, every fold input sample whose pulse overlaps a
   window of 1.5 x the detected duration around each of its transits gets zero weight, in every
   duration; then the search repeats. At most 6 passes (`KR_PASSES=6`). (Details as changed below.)
5. Outputs per star: the best MES per duration, peaks with MES >= 7.1, one `tce` line per pass
   (period, epoch, duration, MES, number of events, largest single-event statistic, MES without the
   largest event), and a status: ok, fallback (needs a NASA code path that is not ported) or fail.

## Known differences from DR25 (by design, for now)
- NASA's TPS vetoes (chi-square tests, robust statistic and others) are not ported. Detections that
  DR25 vetoed are therefore reported too.
- DR25 found second and later TCEs of a star with DV's repeated search, which removes the found
  transits from the flux, fills them and whitens again; here the found transits get zero weight in
  the fold inputs instead.
- Stars needing NASA's pixel-dropout path (a dropout or flare statistic above 1e6) are marked
  fallback and not searched further.
- NASA's `local_max` is missing from the release; a stand-in is used.

## How the pilot will be judged (decided now)
- Recovery (goal 2): a DR25 TCE (table q1_q17_dr25_tce) of a pilot star counts as recovered when a
  `tce` line of that star with MES >= 7.1 has a period within 0.1 % of the TCE's and its transit
  window overlaps the TCE's (epoch difference modulo the period, under half the sum of the two
  durations). Matches only at 1/3, 1/2, 2 or 3 times the period, and period-only matches, are
  reported separately and do not count. Reported: overall, for each star's first TCE, for later
  TCEs, and by MES bins (7.1-10, 10-20, > 20).
- Every missed TCE gets one category: star failed or fallback; not detected (no MES >= 7.1 at the
  period); detected only as a harmonic; period found, epoch wrong; passes used up by other
  detections.
- Exactness (goal 1): the pod unit check must pass bit-identically; the number of gap-filling
  calls declined by the C port is reported (expected: 0).
- Throughput and cost (goal 5): stars per pod-hour, dollars per 1,000 stars (from the ledger rates
  and pod run times), peak memory per star, GPU use, failures by stage, and the projection for the
  full ~200,000 stars. The full run starts only if the projection fits the $200 budget.
- Not judged in the pilot: false alarm rates (inverted and scrambled light curves come later),
  occurrence rates, and any planet claim.

## Changes
- 2026-12-13, about 21:00-21:40 UTC: a first pilot launch ran for about 40 minutes and was stopped
  before any of its recovery results were looked at (only timings were read). Its results are kept
  as `results/p10k` but are not the pilot. Reason: a second independent review (GPT-6.3 Astra, of
  the search, the GPU fold and this plan) found errors in the recovery script and in the search
  passes. Changes, all made before any pilot recovery number was computed:
  - Recovery script: "passes used up" was counted as recovered (`startswith('pass')`); failed and
    fallback stars could count; the denominator was the stars that returned results. Now the
    denominator is the frozen star list (a star without a result counts as missing), and a star's
    status takes precedence.
  - Primary recovery rule replaced by an ephemeris match, because "period within 0.1 % plus one
    overlapping window" accepts transit trains that drift apart over four years at short periods:
    period within 1 % and the detection's predicted transits covering at least 75 % of the TCE's
    predicted transit centres in MJD 54964.0-56423.6 (covered: nearest predicted transit within half
    the sum of the durations). The original rule is still reported, as the secondary rule.
    Categories and their order: missing / failed / fallback; recovered (earliest matching pass);
    ephemeris wrong (period within 1 %); harmonic only (1/3, 1/2, 2, 3 within 1 %); pass limit
    reached without match; no matching detection. DR25 MES bins [7.1,10), [10,20), >= 20 (field
    tce_max_mult_ev). A star found in several result sets: the later (retry) result wins.
  - A detection is a pass the search acted on (`det 1` in the `tce` line, the program's own float
    MES vs threshold decision), not a value re-read from 4-decimal text.
  - Search: epochs and cross-duration masks use NASA's time origin per duration (start of the first
    cadence for even pulse widths, its middle for odd ones; `initialize_search_start_cadence_timestamp`);
    mask bounds rounded inwards (only samples strictly inside the window); ties between durations
    go to the longer one, as NASA's descending loop; empty period grids skipped instead of read; a
    grid over its cap is an error; `KR_PASSES` defaults to 6.
  - Each `tce` line also reports the winner's MES and events on the original, unmasked inputs and
    the fraction of its duration's usable samples removed by earlier masks; the pilot report gives
    the number of later-pass recoveries that need the masks (MES below 7.1 without them). These
    are reported, not used to reject anything.
  - GPU fold: the search uses a kernel variant without the histogram and mean-MES bookkeeping (a
    shared atomic per phase); every pod checks the GPU fold against the CPU reference, including
    exact ties, before searching. Same results by construction; faster.
- 2026-12-13, about 03:45 UTC (14 Dec), GPU fold changed for speed, before any pilot recovery number
  was computed: the search folds with a certified FP16 screening pass followed by exact FP64
  re-evaluation of every phase that could be a period's maximum or minimum (`src/kfold_cuda_screen.cu`,
  design and code from the GPT-6.3 Astra review; `KR_FOLD_SCREEN=0` restores the Kahan float fold).
  Its maxima and lags equal the CPU reference's double-precision result (checked on every pod by
  `fold_gpu_check`, and on Kepler-7: same periods, epochs and passes as the Kahan fold, MES equal to
  about 1e-7). One search folds on a GPU at a time (`KR_GPU_SLOTS=1`): two at once ran 3.8 times
  slower each on an RTX A4000. Measured per search pass on Kepler-7: RTX 4090 1.3 s (Kahan 1.7 s),
  RTX A4000 6.3 s (Kahan 6.1 s).
- 2026-12-14: RTX 3090 tuning sweep (Vast, Kepler-7, 1 pass, run 49218573109): screening fold 3.00 s vs
  Kahan 4.00 s; the GPT-6.3 tuning variants (KR_SCREEN_U/TABLE/POLICY/SMALL) all 2.91-3.12 s, within
  noise, all bit-exact against the CPU (fold_gpu_check strict gate passed on hardware). Defaults stay
  (all variants off). Two searches per 3090 (KR_GPU_SLOTS=2): ~10% more throughput, to be confirmed on a
  full batch before production. Next: period-tiled shared-memory kernel (L2 traffic is the limit).
- 2026-12-14: light curves come from STScI's public AWS mirror of MAST (https://stpubdata.s3.amazonaws.com,
  kepler/public/lightcurves/), falling back to archive.stsci.edu per file. Same files; the KEPLERID header
  check is unchanged. Reason: in the p10kd rerun MAST timed out for most requests from Vast machines (3,649 of
  the 10,000 pilot stars failed at download).
- 2026-12-14: self-lensing search validated (stage slb1): with KR_INVERT=1 the search recovers the five known
  Kepler self-lensing binaries: KOI-3278 (KIC 3342467) at 88.181 d, MES 18.5; KIC 12254688 at 418.74 d,
  MES 24.5; KIC 3835482 and KIC 6233093 at half their periods (two pulses), their two pulses being the
  strongest single events, 683.4 d and 727.7 d apart; KIC 8145411 one strong pulse (SES 8.3), the second
  weak. Budget for the new research directions (self-lensing, glitch mask, single transits, extensions,
  anomalies): $500 (Nick, 2026-12-14).
- 2026-12-14: GPU fold_periods stand-in hardened after the MAI-2 review (out-of-range periods/step, float
  underflow, histogram parameters, results beyond NASA's +-1e7 initial extrema and allocation/lock failures go
  to NASA's fold; one cleanup path). MAI-2 traced every use of the three diagnostic outputs in NASA's TPS:
  stored and exported only, never read by a detection, veto, candidate status or TCE value. Local check on a
  NASA-style grid (tests/octave/foldmex): identical best-phase lags on 23,972 periods; MES differs at 6 periods
  through exact half-cadence ties (documented phase-arithmetic difference); NASA's fold_phases refolds every
  candidate period, so reported TCE values come from NASA's own code.

## 2026-12-14 — MAI-2 review 3: nasa_star.sh and shared_glitches.py
- nasa_star.sh: status "ok" now requires all 14 durations (or the KR_TPS_DURATIONS list, labelled
  durations-subset), one line each, finite MES/period/epoch/candidate, no -1 sentinel, a search_s line and
  "TPS: done" in the log; anything else is "partial" with the reason. LC_ALL=C. Missing fields print NaN.
- star_common.sh: per-KIC flock (a second run of the same KIC exits 3); an ok/partial result is kept unless
  FORCE=1. kr_paths.m: private symlink made atomically (ln to a temp name + mv -T) and checked.
- shared_glitches.py rewritten: windows 1.5/3/6/12 h on two half-offset grids; local background (larger of
  the medians before/after, ±15 d) instead of one mission-wide rate; Bonferroni over all windows tested;
  Poisson tail fixed for k <= lambda (old code could return 0 there); input lines validated and rejects
  logged; options validated. Output is a candidate list, not a mask (crosstalk can mimic a glitch).
  Not done yet: CCD module/output stratification (needs a KIC->channel map), per-duration tests,
  threshold-based SES export instead of top N. Synthetic test: tests/py/test_shared_glitches.py (CI).

## 2026-12-14 — MAI-2 review 4: KR_INVERT export and KR_SES_PEAKS
- export_tps.py (KR_INVERT=1): target-gap mask (flux, cadence gap, uncertainty) formed first; each
  quarter's data segment is reflected about the median NASA's median_correct_time_series takes (first to
  last valid cadence, gap zeros included), so the normalized inverted series is the negative of the normal
  one with the same scale (synthetic check: max deviation 2e-5 of a 1% dip from the gap-zero rank shift).
  Flux written with 9 decimals when inverted (normal runs unchanged). Documented: TPS's positive-outlier
  fill is one-sided, so the inverted run's false alarms compare with NASA's DR25 INV run, not the normal run.
  The p10ki run (launched before this) used the per-quarter median of valid flux: same detections expected,
  SES scale may differ by the segment-median ratio (~1e-3).
- kr_search.cu (KR_SES_PEAKS): one pick per event (suppress the contiguous run above half the peak, at
  least half a pulse width each side) instead of a fixed ±1 pulse width; 7th field edge=1 when the pulse
  window touches a gap/fill/series end; strict parsing 0..1000; checked allocations (exit 3 on OOM); GPU
  lock on by default (/tmp/kr_gpulock; KR_GPU_LOCK_DIR=none to disable). shared_glitches.py reads 6 or 7
  fields, --no-edge to drop edge events.

## 2026-12-14 — MAI-2 review 5: fixes to review-4 changes
- export_tps.py (KR_INVERT): NASA fills intra-segment gaps by linear interpolation before taking the
  segment median (fill_optional_field_values.m), not zeros. Reflection point now = median of the linearly
  filled segment; since linear fill commutes with reflection, NASA's normalized inverted series is the exact
  negative of the normal one (synthetic check with a 30% interior gap: 1e-16). Inverted flux written %.17g.
  p10ki2 (running) uses the zero-filled median: scale error ~ the gap fraction x flux trend (small for
  ordinary quarters); detections unaffected.
- kr_search.cu SES: stop at the first non-positive peak (dips only); suppression bridges sub-pulse-width
  dips (one event's ringing) and is capped at hw + 4 pulse widths each side; edge inclusive at both ends;
  default GPU lock dir per user (/tmp/kr-gpu-<uid>, 0700, owner-checked), lock files O_NOFOLLOW 0600.
- res_git.sh: conflict resolution only in a real rebase stop; CSV union needs both sides present with the
  same header, normalizes CR/trailing blanks; vast.yml artifact also keeps ledger.csv and per-machine logs.
- New: tools/analysis/single_events.py (single/double-transit candidates from ses lines, glitch-masked,
  known TCE/KOI transits removed with a wider window around strong signals) and
  tools/analysis/vet_events.py (light-curve plots + shape metrics around events).

## 2026-12-14 — MAI-2 review 6: single_events.py, vet_events.py
- single_events: all ses lines of a KIC aggregated over files (deduplicated); input validation; known
  signals need finite kepid/period/epoch, blank/bad duration -> 6 h, unknown MES treated as strong (+3 d
  ringing window), --ttv-days 0.3 timing allowance; events clustered transitively before picking each
  cluster's strongest; noise floor needs >= 5 lower-rank values (falls back to the lower half of the list);
  a single is disqualified only by competitors that pass the same contrast test (n_competing reported);
  doubles need separation >= max(1.5 d, 3 x duration).
- vet_events: S3 listing must say IsTruncated=false; cache trusted only via a MANIFEST written after a
  complete download; per-process temp files, FITS column check, per-star lock; retries with backoff;
  failed.csv + exit 2 when any star could not be vetted. Metrics: baselines kept clear of the event by
  max(0.5 dur, 0.1 d); SNR uses max(white/sqrt(n), red noise of duration-long bin means); step in the same
  units; valid_frac_in >= 0.6 required; gap_near and one-sided baselines are flags, not vetoes.
- Check: Kepler-700 c (both transits), KIC 6342758, 10683701, and 9662267 transit 2 pass; the four
  marginal "new" events (SNR 2-6 with red noise) and two cosmic-ray events fail.

## 2026-12-14 evening: clipping, NASA path, platforms
- Single-cadence clipping (KR_CLIP_SINGLE=6, export_tps): clip500 vs noclip500, the same 500 stars and
  code. SES >= 7.1 events go from 7409 to 7100 (-4%), SES >= 8 from 5687 to 5412 (-5%). DR25 TCE
  matches: 0 lost, 1 gained (KIC 10356840). DECISION: provisional ON for the production single-event
  search, pending the injB/injC check that clipping costs no ultra-short-period recoveries. Both
  runs are still in progress on Vast.
- NASA path nasa1c (20 stars, STAR_TIMEOUT 9300 s): 19 ok, 1 timeout (KIC 2996015: the "analysis
  of prospective detections" loop takes ~850 s per pulse duration). The period matches DR25 TCE 1
  on 9 of 10 stars whose TCE 1 has MES > 13. The mismatches (2983000, 3869649, 3558145) are DR25 TCEs
  that never became KOIs; no detections on the 7 stars without a TCE. TPS time 167-5489 s per star.
- Octave 11.1 (laptop, Ubuntu 26.04) fails every star with "fill_outliers: function called with too
  many inputs" (the waveletClass private helper, called from augment_outlier_vectors). Octave 8.4
  (Vast, RockPro64) is fine. Under test: lap2 without the fast shims.
- vet_events writes a per-star checkpoint (metrics.partial.jsonl) and resumes after a kill.
- MAI-2 review 7 (slb_shape, vet_events, self-hosted workflows), 2026-12-14.
  - vet_events: checkpoint v2 (one line per candidate, keyed by mode, KIC and every event time and
    duration; accepted only when complete), fsync, out-dir lock, duplicate input rows skipped.
  - vet_events: one-sided or gap-adjacent events no longer pass; they get review=1 if SNR >= 7. On
    round 2 this removes exactly the 3 passes rejected by eye (11231635, 11968678, 6294922).
  - Self-hosted workflows: permissions contents: read, checkout persist-credentials: false.
  - MAI-2 said fork-PR approval is unnecessary here. That is wrong: a fork PR can add its own
    workflow file that targets the self-hosted labels, so keep "require approval for all outside
    collaborators" on.
  - The slb_shape findings (conservative stacked SNR, quadrature errors, the var_amp quantile, a
    many-event rule, input validation) go to Kitty (task 6/8), who owns that file.

## 2026-12-14 night: pilot verdict (8,803 of 10,000 stars searched) and the next stage
- Correction to the entry above: the laptop's "fill_outliers: function called with too many inputs"
  is NASA bug #7, not Octave 11. The laptop and RockPro64 workflows never applied the patch that the
  pods apply. scripts/get_nasa_code.sh now applies it everywhere. The laptop still runs Octave 11.1,
  not the frozen 8.4, so its NASA-path results get checked against the Vast run on the same 20 stars
  (lap3) before any are used.
- Pilot report (tools/analysis/pilot_report.py, p10ks + p10kr; 1,197 stars still rerunning as p10kr2):
  - 8,788 ok, 15 failed.
  - Recovery by the frozen rule: 633 of 1,467 DR25 TCEs on searched stars (43%).
  - Split by DR25 KOI disposition: confirmed planets 135/136 (99.3%), candidates 60/68 (88%),
    false-positive KOIs 170/192, TCEs that never became a KOI 268/1,071 (25%; mostly systematics
    that NASA's vetoes and DV also produce).
  - The one confirmed planet missed: K00220.02 (KIC 7132798, P 4.125 d, MES 16.8), the second planet
    of its star. The 8 missed candidates have MES 7.2-8.7 (threshold effects) or a pass limit.
  - So the search finds planets; the low headline number comes from systematics TCEs.
  - Cost: $0.32 per 1,000 stars (623 stars per pod-hour on RTX 3090s). Projection: 200,000 stars for
    $64, inside the $200 rule.
- Decision: continue in the frozen shuffled order with the pilot's configuration (KR_PASSES=6,
  KR_SES_PEAKS=30, no clipping, because injC is still pending).
  - Stage s20k: shuffled IDs 10101-30100 (data/lists/s20k.txt, random.Random(20261213), reproduces
    pilot10k exactly), 10 x RTX 3090.
  - The remaining ~170,000 stars follow once s20k's accounting and cost match the pilot.
- Pilot complete (p10kr2 added, 2026-12-14 23:00): 9,982 of 10,000 stars ok, 18 failed. By the frozen rule
  749 of 1,696 TCEs (44%); by disposition on searched stars: confirmed 161/162 (99.4%), candidates 69/78,
  false-positive KOIs 209/235, never-a-KOI 310/1,221. $0.32 per 1,000 stars. pilot_report.py now prints
  the disposition split and lists every missed confirmed planet or candidate.
- vet_periodic.py (new) vets periodic detections: odd/even, secondary, per-transit consistency, SAP/PDC,
  shape, and the source offset from the centroid shift. Checked on Kepler-7 b and Kepler-10 c (pass) and
  EB KIC 6153219 (fails). Kepler-90's long-period planet fails 'secondary' because the other planets'
  transits fall at other phases: a known limitation on multi-planet stars.

## 2026-12-15 early: tools, vetting and decisions (Claude, taking over from the other chat)
- Artifact zip downloads are blocked from the cloud sessions. collect.yml (push branch collect-run, collect.conf)
  copies a run's CSVs and the plots of its passes to branch `collected`. analysis.yml (push branch analysis-run,
  analysis.conf) runs network-only checks on a free runner and commits the output there too.
- vet_periodic.py: transits with fewer than half their cadences are skipped (fixed 4 crashes out of 1,728).
- KIC 10284655: the pixel difference image puts the dimming on the target (0.11 arcsec, 0.34 sigma), and TESS is
  too noisy to see this transit (details in candidates/README.md). It stays the lead candidate.
- Decisions on ideas from Nick (2026-12-15):
  - Videos of pixel data for a video-capable model: not now. A static difference image answers the same question
    (where the dimming is) with a number, and it is checked on Kepler-7 b. Revisit only if vision triage on
    static plots works and a neighbour question remains open.
  - Other light-curve surveys: TESS checked for KIC 10284655 and too noisy. Ground surveys (ZTF, ASAS-SN,
    ATLAS) have per-point errors of 1% or worse on these stars, so a 0.1% transit is out of reach. Kepler
    remains the data set; other surveys only for deep (>1%) events or for star properties.
  - Cheap OpenRouter models: calibrate vision triage on llm/vt_pilot (30 plots, all labelled now) with free and
    the cheapest paid image models (llm/vision_triage.py, cap $0.50 a run) before using it on vetting plots.
- diff_image_periodic.py (new): difference image stacked over all transits of a periodic candidate, grouped by
  CCD layout, source position by centroid and by a point-source fit, combined on the sky. Checked on a synthetic
  4-quarter case (on target vs neighbour 8 arcsec away) and on Kepler-7 b (0.29 arcsec, a systematic floor).
  The positive-difference centroid is biased toward the box centre at low SNR; the point-source fit is the
  number to use. Positions are only meaningful when the stacked pixel depth is at least 3 sigma.
- KIC 12166755 stays a candidate after pixel, null and catalogue checks, with a caveat: Gaia shows it is two
  stars 0.26 arcsec apart (details in candidates/README.md).
- Free and cheap OpenRouter models: the review jobs in llm/ already exist (paid gpt-6.3-astra); a free-model
  review of the follow-up tools was added as a cheap first pass. It supplements Nick's MAI-2 reviews and
  does not replace them. No NVIDIA skill is available in these sessions, so no GPU-code review from it.
- vet_periodic.py centroid error fixed (it divided by sqrt(n_tr) twice, so cen_sig was ~sqrt(n_tr) too large;
  pilot median 18). The centroid-offset fail still also needs cen_offset_pix > 1. No pilot pass changes.
- diff_image_periodic.py errors now come from a bootstrap over whole transits (one trend fit per transit makes its
  cadences correlated); found by the free-model code review. KIC 12166755: 369 +- 65 ppm, PSF offset 0.73" (1.1 sigma).
- KIC 12166755 downgraded to "weak, probably noise": the star rotates in ~23.2-23.5 d and its light curve gives
  box peaks as strong as the 22.91 d candidate at unrelated periods (23.397 d, 22.824 d). New check for every
  periodic candidate before calling it real: scripts/analysis/peak_windows.py at a few nearby windows (and the
  rotation period if known); the candidate must stand clearly above them. A fixed-period random-epoch null test
  (vet_null.py) is not enough because it ignores the search over period.
- 2026-12-15 09:05 UTC: ultra-short-period searches (KR_MIN_PERIOD < ~0.35 d) now fold on the GPU. injB2 and
  injC2 searched 0 of their stars: periods with more than 4,096 transits per phase made the screening fold fall
  back to the CPU reference, and every star hit the 30-minute search timeout. Such calls now use the exact GPU
  fold (kfg_fold_periods, within 2e-5 of the CPU); fold_gpu_check tests 8-20-sample periods on every pod. The
  DR25 grid (P >= 0.5 d) never reaches this path, so the main run is unchanged. Reruns: injB3, injC3.
- 2026-12-15 09:05 UTC: vision triage calibration (llm/vt_pilot, 30 labelled plots, $0.018 for all models):
  deepseek-v4.1-flash 77% 6-class, keeps 4 of 5 transit-like plots (misses single-transit 7541738), rejects
  96% of the rest; best free model (meta muse-ember-1.1) 63%, 4/5, 88%; other free vision models answer too
  rarely to use. Decision: the vision model only orders plots for a person to look at (transit-like first);
  it never removes a candidate.
- 2026-12-15 09:13 UTC: code review with OpenRouter models. A free model (nemotron-3-ultra, $0) reviewed the USP
  fold fix usefully: no state left behind on the fallback path, kernel time correct, and the new test did not
  check lags (fixed). DeepSeek flash spent its whole 12k-token budget reasoning and returned nothing; for
  review jobs give it REASONING=low or more tokens. Free-model reviews are a cheap first pass before MAI-2.
- 2026-12-15 10:45 UTC: s20k matches the pilot, so the full run starts (rule above). s20k on 7 of 10 RTX 3090s
  (3 found no offer under $0.30/h; fixed in scripts/vast_bench.sh): 13,890 ok, 38 failed, 6,072 not run.
  Same as the pilot: 43.4% of DR25 TCEs on searched stars recovered (pilot 41.6%), best MES >= 7.1 on 45.3%
  of non-TCE stars (pilot 44.2%) and 98.4% of TCE hosts (98.4%), $0.39 per 1,000 stars (pilot $0.39 in the
  same report). The 6,000 stars of shards 7-9 run now (run 49518817206, same settings, stage s20k).
  - Rest of the run: shuffled IDs 30101-200038 as data/lists/main01..main09 (20,000 each, main09 9,938),
    stages main01..main09, with the pilot configuration unchanged (KR_PASSES=6, KR_SES_PEAKS=30, no
    clipping; injC3 decides clipping only for a later, separate pass). RTX 3090 first, A4000/A5000 when 3090
    offers run out, MAX_RATE $0.30/h. Projection about $70 for 170,000 stars, inside the $200 rule.
- 2026-12-15 10:45 UTC: KIC 12166755 upgraded back to "weak candidate, alive". Kitty's spot-aware fit
  (tools/analysis/gp_depth.py, task 13) gives 384 +- 51 ppm (7.5 sigma) at the candidate ephemeris and only
  92-195 ppm (1.9-4.4 sigma) at the four noise peaks that matched it in white-noise SNR (19.108, 22.824,
  23.319, 30.206 d); the per-year depths now agree (255, 304, 488, 430 ppm; chi2 ~3 for 3 dof, was 19).
  40,000 random period/epoch trials (5-60 d) in the same fit: SNR std 1.07, max 4.2, none at 5
  (tools/analysis/gp_random_trials.py). Remaining worry: P 22.91 d sits on the 22.9-23.5 d rotation period.

## 2026-12-15 11:30 UTC — injB3/injC3 (ultra-short-period injections) and the clipping decision
- injB3 (P >= 0.2 d grid, durations from 0.5 h): 254/300 recovered, 253 at the true period. injA (DR25
  grid) recovered 222/300 but every one below 0.5 d at 2x or 3x the period.
- injC3 (injB + KR_CLIP_SINGLE=6): 253/299 (one star timed out); two stars flip, one each way.
- Decision: single-cadence clipping stays off. The main run's frozen configuration is unchanged. A
  separate ultra-short-period pass (KR_MAX_PERIOD=2, KR_DUTY_MAX=0.35, durations 0.5-2 h) goes ahead
  as research work after a timing pilot; table in docs/extensions.md.

## 2026-12-15 11:45 UTC — main03 launched; ultra-short-period timing pilot
- main03 (shuffled IDs 70101-90100) launched alongside main01/main02, run 49528594372, mixed GPU types.
- uspk1 (research budget, tag research): the 995 stars of data/usp_known.csv with KR_MIN_PERIOD=0.15
  KR_MAX_PERIOD=2 KR_DUTY_MAX=0.35 KR_DURATIONS=0.5-2 h, KR_PASSES=3 (2.77M periods vs 3.84M for DR25).
  Measures cost per star and recovery of known ultra-short-period planets before any all-star USP pass.
  Run 49528731797.

## 2026-12-15 12:45 UTC — KIC 11259686 (Kepler-512) 18.52 d signal promoted to candidate
- Survives masking Kepler-512 b (88+-10 ppm, 9.2 sigma; random-ephemeris trials max 3.5 sigma); on the target's
  pixels; V-shaped and grazing-short (b ~0.97). Main risk: Gaia G=18.56 star 1.68 arcsec away (blended EB).
  Details in candidates/README.md. gp_depth --mask (Kitty task 18) merged.

## 2026-12-15 14:20 UTC — vetter v2 (the vetter was rejecting half the real planets); Gemini; RockPro64
- Check (brainstorm #2): vet_periodic v1 on the 195 confirmed DR25 planets the search recovered on s20k
  stars passed only 98 (vet run 49549752634). Causes: the depth-consistency chi2 used the out-of-transit
  scatter, which underestimates a masked transit window's error (median reduced chi2 on empty phases 1.38),
  so with hundreds of transits real planets failed; other planets of the same system fell in the windows;
  flux-weighted centroid shifts of 1-3 px are common on confirmed planets.
- Decision: vet_periodic v2 (a2daac9) is the vetter from now on: errors calibrated on 4 empty phases,
  up to 2 % of transits clipped at 4.5 sigma, other DR25 KOIs cut out (--known
  data/known/dr25_koi_ephem.csv), secondary > 3 % of the depth at 5 calibrated sigma, centroid offset
  fails only past 3 px (1-3 px = warn centroid-check, look at a difference image). Local test: 185/195
  confirmed pass (5.1 % fail; the rest are TTV systems, very low SNR, one EB-like secondary), 197/245
  DR25 false positives on s20k stars still fail. Thresholds were tuned on these two sets.
- Every earlier vet result (pilot 1,728, p10kr2, s20k 2,968) is re-vetted with v2; the pilot set is
  running now (vet-run), s20k after its report is rebuilt with shards 7-9.
- RockPro64 rk1 (run 49548308067): both stars failed in 36 s with "package signal is not installed"
  (Octave). The board needs Octave's signal package; installing it there is Nick's call.
- Gemini: Nick added a free-tier key; the workflow cannot see it under any usual Actions secret name, so
  Gemini Flash is calibrated through OpenRouter (or-gemini) meanwhile.

## 2026-12-15 15:00 UTC: second planets, MES check, quality flags, RockPro64, outside reviews
- KIC 7132798 (K00220.02, the one confirmed planet the pilot missed): kr_search found it in pass 2 at the
  right period, but at MES 6.98 (below 7.1), while the same ephemeris on the unmasked inputs gives 21.7 and
  DR25 16.8. Cause: masking zeroes the fold inputs but the whitening still sees planet 1 (MES 400) in the
  flux, so the noise estimate is inflated for every later pass. Across pilot + s20k, later DR25 TCEs come back
  at a median 0.96 of NASA's MES, against 1.005 for first TCEs found in pass 1.
- Decision: kr_search gets KR_REWHITEN=1 (off by default, frozen runs unchanged): after each detection its
  transits are replaced in the flux by a straight line between the medians on either side (+-0.75 D + 1
  cadence), the star is whitened again and all detections so far are masked. KIC 7132798, same dump, CPU
  build: K00220.02 at MES 18.31 (3.0 h, P 4.12518 d). Pass 3 then found a 3-event 214 d signal dominated by
  one event (MES without it 3.4): not robust, filtered as usual.
- Research stage rwk1 (vast run 49564746073, research budget): the 1,012 KOI hosts of pilot10k + s20k
  (data/lists/rw_koi1012.txt) with KR_REWHITEN=1 and 10 passes. Passes 1-6 measure re-whitening alone against
  the masked runs (later-TCE recovery is 19.9% there); passes 7-10 measure more rounds. If later-TCE recovery
  rises clearly with no rise in non-robust detections, KR_REWHITEN=1 becomes the setting for main04 onward and
  the earlier stages' KOI hosts get a rerun.
- Our MES vs DR25 MES, 2,115 recovered TCEs of pilot + s20k (tools/analysis/pilot_recovery.py --list now
  prints our MES): first TCEs found in pass 1, median ratio 1.005 (n 1,347; NASA MES 7.1-8.7: 1.04, 8.7-10:
  1.02, 10-20: 1.00, >100: 0.98); confirmed planets 0.995 (n 408). Our noise estimate is not pessimistic, so
  near-threshold losses do not come from a MES scale offset.
- Quality flags in the vetter: on 197 confirmed planets in the light-curve cache, 8.5% of finite in-transit
  cadences carry a non-zero SAP_QUALITY, the same as out of transit (8.3%); no planet loses its transit
  cadences selectively. Most are rolling-band flags (bits 17-18) and bit 13. Dropping them costs every signal
  about 4% in SNR; keeping rolling-band cadences is a possible vetter v3 change, not urgent.
- Vetter v2 on the pilot's 1,728 robust detections (vet run 49555545648): 17 pass, none matching a DR25 TCE or
  KOI period. Several are known patterns (365-375 d annual systematics: 8081145, 11753994; 6953912 and
  2853889 already rejected by eye), so v2 needs an annual-period flag. The reviews also point out that v2's
  cut-offs were tuned on the same 195 confirmed / 245 false-positive sets it was scored on; the 95% has to be
  re-measured on main01 onward before anyone quotes it.
- RockPro64: Octave runs in the Ubuntu 24.04 chroot at /userdata/ubuntu (scripts/rockpro64_runner.sh), not
  in Batocera, which has no apt or sudo. The chroot's install list now includes octave-signal; on the existing
  board it is one root command (in the workflow's error message). Board results stay a side comparison.
- Two outside reviews (Opus, pasted by Nick): candidate wording changed in candidates/README.md ("Current
  status"). Kepler-512's 18.5 d signal is a signal of interest, likely a blended EB; 12166755 is weak, more
  likely rotation; 10284655 needs a same-channel check at MJD 55990.7 and Gaia stellar parameters; 5868059 is
  a single transit. Further planned from the reviews: a sub-threshold search (MES 6.0-7.1) on multi-planet
  systems with injections and flipped-light-curve false alarms, and 15-48 h durations only after injections
  show a gain.

## 2026-12-15 14:55 UTC: Kepler-512 free tests, Copilot tests
- Kepler-512 18.52 d (candidates/k512/): season depth vs the neighbour's aperture share (Gaussian PSF with the
  width fitted to each quarter group's image; Kepler PRF files are not reachable from here) and a target vs
  neighbour fit of the stacked difference image are both inconclusive at 0.42 px separation (details in
  candidates/README.md). Decision: no more Kepler-pixel work on it; the next step is resolved photometry of
  the G=18.6 neighbour during a predicted transit (+-0.9 h in 2027). Kepler-512 b TTVs about 30 min, no leak.
- PR #10 (Copilot, tests only) merged: 7 tests for tools/analysis/single_events.py. They document that a
  second transit at half the strength of the first is never reported as a double and that an event inside a
  known planet's removal window is dropped; both matter for the planned sub-threshold search and are noted for
  a single_events v2, not changed now.

## 2026-12-15 15:10 UTC: vetter v2.1 on held-out planets; s20k passes; RockPro64 install helper
- Held-out check asked for by the outside review: main01 + main02 det=1 TCEs matched to DR25 KOIs (period within
  1 %, phase within half the summed durations) give 207 confirmed planets and 312 false positives on stars not in
  s20k. Vetter v2 as frozen: 189 confirmed pass (91.3 %), 50 false positives pass (16.0 %). The 95 % measured on
  s20k does not hold out of sample.
- Decision: vetter v2.1 = two of the GPT-5.1 review's suggestions, both tested on held-out data before merging:
  per-transit error floor 15 % of the depth (was 10 %) and max_frac over the transits kept after the clip (a
  single clipped outlier no longer counts as "one event"). Held-out: 193 confirmed pass (93.2 %), 53 false
  positives (17.0 %). Its "unsigned max_frac" suggestion was not taken: the signed form is deliberate.
- New metric wing_frac / wing_sig (dip at 0.75-2.5 durations with +-3 durations masked from the trend). As a
  failure it caught 7 of the 47 s20k passes (starspot-like modulation, wide eclipses) but cost 4 held-out
  confirmed planets for 1 false positive, so it is a warning (`wide-dip`), not a failure. Periods of 330-400 d
  get the warning `annual-period` (Kepler's ~372 d orbit; Kepler-452 b is at 385 d, so not a failure).
- Rule from the brainstorm (#2): more than 5 % of confirmed planets still fail (6.8 %). The 14 held-out
  failures are spread over secondary (4), sap-pdc (3), odd-even (3), snr (2) and single others; no one change
  fixes them without tuning on the set that measures it. So v2.1 is frozen as is and the pilot, s20k and
  main01+02 detections are re-vetted with it; the 6.8 % is quoted with every pass count.
- s20k v2 passes (47, 45 stars), with DR25 stellar parameters (Berger 2020 and the Kirk 2016 EB catalogue
  came back 404 from VizieR's asu-tsv path; refetching via TAP): 4563149, 8841113, 5801925 are on giants
  (R 46, and more, Rsun: a planet would be 130-280 Earth radii); 2305311, 2720594, 5471016 last 3.4-4.7x
  longer than a central transit on their star allows; 11859811 (SNR 62), 7466828 and 2305311 are broad
  modulation by eye (plots) and wide-dip by metric. Planet-sized, duration-consistent, centroid-quiet ones
  left for a closer look: 6442735 (18.78 d, 62 ppm, 0.9 Earth radii), 10989620 (21.51 d, 1.1 Re, SNR 7.0),
  12307455 (5.60 d, 1.2 Re), 9008737 (14.75 d, 1.2 Re), 3937814 (10.73 d, 1.5 Re). 11037498 (315 d on an M
  dwarf) has a secondary of equal depth at phase 0.5: if real, the period is 157.7 d.
- Kepler-512 18.52 d, Gaia DR4 (analysis 20261215T132731Z): the G=18.6 neighbour is flagged possibly variable
  (score 0.20), RUWE 1.43, no eclipsing-binary or transit solution; the target is variable (solar-like, a
  4.15 d rotation segment); DR4 lists the two as a pair. Nothing there decides the source.
- RockPro64: scripts/rockpro64_apt_helper.sh (run once by hand as root on the board) gives the runner
  installs of named Ubuntu archive packages through one root-owned helper; the workflow uses it for
  octave-signal. Its signal check also passed when the package was missing (the pipe hid the exit code).

## 2026-12-15 15:35 UTC: known-signal list was incomplete; main03; ora1; uspk1; launches
- Correction: "none matching a KOI or TCE period" for the s20k and pilot vetter passes were checked against
  DR25's 8,054 KOIs only. The cumulative table has 9,564 KOIs (every delivery), and there are Q1-Q16 and DR24
  TCE lists too. Now in data/known/all_known_signals.csv with tools/analysis/xmatch_known.py (plus the Kirk 2016
  EB catalogue). Of the 47 s20k passes, 16 match a known signal: K04084.02 (3937814, 10.73 d), K05283.01
  (6442735, 18.78 d), K05849.01 (10989620), K04670.01 (9837828) are KOI candidates that DR25 did not
  re-detect, K02768.02 (9008737) is confirmed, K04434.01 (2305311) a false positive, 11859811 a catalogued EB,
  and eight more are DR24 / Q1-Q16 TCEs. So the five "closer look" stars of the 15:10 entry were known KOIs;
  recovering DR24-era candidates that DR25 lost is a check that works, not a discovery. 31 passes are new,
  all small (SNR 7-13) and most with a flag (giant, too long for the star, wide dip, centroid shift, annual);
  none stands out. Of the pilot's 17 passes 13 are new; 12166755 and Kepler-512's 18.5 d stay new.
- main03 report (reports/main03): 11,451 of 20,000 stars searched (8,500 missing: machines that never came up
  or stopped early). On searched stars 877 of 1,915 DR25 TCEs recovered; confirmed planets 153/154,
  candidates 66/70. Retry stage main03r1 (8,549 stars, data/lists/main03_retry1.txt, 8 machines) launched.
- main04 and main05 launched at 15:12 with the main settings and 12 machines each (no KR_REWHITEN; rwk1 still
  running). The vet workflow now uses 12 shards: with 20 it took every hosted job slot of the public repo and
  the Vast controller jobs sat queued behind it. The v2.1 re-vet of 9,106 robust detections (pilot, s20k,
  main01+02; candidates/periodic_revet_v21.csv) restarted on 12 shards.
- ora1 (Oracle VM, NASA path, the 20 nasa1c stars): 17 ok, 3 failed (2996015 fails on Vast too; 10666592 and
  3329204 hit the star timeout). On the 17, 238 per-duration maximum rows: 182 identical to Vast, MES
  differences median 0, 95th percentile 0.035, largest 0.78 (a sub-threshold long-period row whose best period
  moved). Different CPUs, same answers within noise; the VM is free but slow (~4,000 s a star).
- uspk1 (USP search settings on 995 known-USP stars): only one machine returned, 358 stars (352 ok). On them,
  confirmed USPs 19/19 and candidates 27/32 found at the right period; most false positives come back at twice
  the period (EBs). Cost ~$1.75 per 1,000 stars, about 5x the main search; an all-star USP pass would cost
  ~$300 and is not planned inside the main budget.

## 2026-12-15 16:30 UTC: v2.1 re-vet done (on Oracle); vision models; Oracle, Vultr, RockPro64
- Vetting moves to the Oracle VM (.github/workflows/vet-oracle.yml, branch vet-oracle-run): 20 processes in one
  job, no hosted job slots used. The 9,106-row v2.1 re-vet took 687 s there (run 49586180895); the same list on
  12 hosted shards (49575936885) is still running and will be compared row by row before hosted vetting is retired.
- Re-vet result: 94 pass (pilot 17, s20k 44, main01+02 33); candidates/revet_v21_passes.csv. 28 match a known
  signal (24 DR24 TCEs, 2 KOIs: K05283.01 candidate and K02768.02 confirmed, 1 Kirk EB, 1 Q1-Q16 TCE). Of the 66
  new, 25 fail the DR25 star check (12 giants, 6 duration > 2x the central-transit duration, 5 radius > 22 Re,
  2 no stellar row), 41 remain; most are 10-100 ppm signals at 0.5-5 d with hundreds to thousands of transits.
- The five strongest short-period new ones all look like stellar or neighbour variability, not transits:
  5632939 (0.529 d: 4+-4 ppm in the first half of the mission, 94+-4 in the second, brightening at phase 0.5,
  centroid 2 px at 27 sigma), 5963726 (0.565 d: ~0 ppm in seasons 0 and 2, 61 in 1 and 3), 7191877 and
  9107617 (brightening at phase 0.5, halves differ), 4833652 (same depth at phase 0.5, so the period is 0.355 d,
  below TPS's 0.5 d floor; centroid 1.1 px at 15 sigma). Decision: test half-mission, season and phase-0.5
  checks as vetter v2.2 rules on the held-out planets (main01+02) before applying them; no candidate is called
  new until it survives those.
- Vision triage (llm run 49582148663, Gemini through paid OpenRouter, no free-tier limit; $0.12): DeepSeek
  v4.1 Flash 0.80 accuracy, 5/5 transit plots kept, 96 % others rejected; Gemini 3.1 Flash-Lite 0.83, 3.7 Flash
  0.80, 3.6 Flash 0.77, each kept 4/5 (all miss single-transit 7541738). DeepSeek stays the vision model.
- Oracle main-run share: none. The VM has no GPU; the NASA path there does 57-200 stars a day, roughly 150x the
  cost per star of Vast ($0.36 per 1,000). Oracle does vetting and CPU analysis instead. Spend reported by Nick
  at 16:06: $2.34; estimate ~$0.5 an hour while the VM runs (12 OCPU + 80 GB, list price, not confirmed on
  Oracle's page), so the $300 credit lasts ~3 weeks of continuous running. This repo has no Oracle API key: the
  VM is started and stopped only from Oracle's console.
- Vultr: VULTR_API_KEY works (read-only listing 49392672667): $260 credit, but the only GPU plans (L40S) show 0
  regions available, so no GPU profiling there. Not used; the whole main run costs ~$60 on Vast, so fold
  profiling cannot save much.
- RockPro64: Nick ran scripts/rockpro64_apt_helper.sh (sudoers parsed OK). rockpro64-run updated to nasa-gpu;
  run 49583807131 installed octave-signal and is searching the 2 rk1 stars.

## 2026-12-15 16:47 UTC: vetter v2.2; outside review of a sub-threshold search on planet hosts
- vet_periodic v2.2 (branch vet-v22, merge after CI): fails antiphase / half-period (box at phase 0.5:
  |depth| > 0.4 of the transit at > 4 sigma), half-mission (first vs second half differ by > 4 sigma),
  seasonal (season depths chi2 p < 1e-3 and the shallowest season < 0.3 of the mean). On v2.1 passes:
  held-out main01+02 confirmed 192 of 193 kept (lost K03237.01, seasonal), false positives 42 of 53 kept;
  s20k confirmed 189 of 190 kept (lost K02045.03, antiphase), false positives 40 of 50 kept. The 94 re-vet
  passes drop to 46. v2.2 is the vetter for everything from here on.
- Outside review (Opus, relayed by Nick): best niche = extra planets around the ~3,069 DR25 KOI hosts, at MES
  7.1-10 that DR25 vetting lost and 6.5-7.1 below the threshold. Checked against the repo: kr_search takes the
  threshold as argv[2] and search_star.sh never passed it (now KR_THRESH, unset = 7.1); vet_periodic's snr
  floor was fixed at 7 (now --min-snr, default 7); KR_INJECT_RANDOM injects 100-3,000 ppm, not a chosen MES.
- Taken: (1) the host stage is gated on rwk1: re-whitening must bring later DR25 TCEs back near NASA's MES;
  (2) if it does, a host stage at KR_THRESH=6.5 for P <= 30 d (7.1 above; no sub-threshold past 100 d) with
  normal, KR_INVERT=1 and injected copies of the same hosts, injections set by MES from each star's noise;
  (3) go/stop: proceed below 7.1 only if inverted-host detections that survive v2.2 with --min-snr 5.5 and
  the stellar-density cut are <= 1 per 0.25-wide MES bin; never 6.0 without that.
- Not taken as fact: the review's planet yields (20-60 candidates, 5-15 validatable) and its false-alarm
  rates come from scaling and from our pilot inverted runs on stars without KOIs; they set expectations only.
  Our own inverted-host run decides. 15-48 h durations, all-star USPs, giants and crowded apertures stay
  out of the main budget, as before.

## 2026-12-15 16:58 UTC: plot triage of the 20 new v2.2 passes (Oracle run 49594887435)
- Already known candidates, recovered again by v2.2: KIC 11259686 (Kepler-512, 18.52 d) and KIC 12166755 (22.9 d).
- Second signals around planet hosts, box-shaped, depths consistent transit to transit, centroid about
  4 sigma (under 1 px): KIC 7287677 24.25 d 130 ppm (host K04815.01 at 18.37 d, ratio 1.32, no alias) and
  KIC 7047824 8.47 d 164 ppm (host K02806.01 at 24.75 d, ratio 2.92, no alias). Plus KIC 5631257 5.03 d
  62 ppm (no host; chi2 p 0.08, weak). These three go to stacked difference images and null epochs
  (analysis-run, scripts/analysis/pdiff_v22_top.sh).
- Not taken further (plot look): 9970558 (367.5 d, Kepler's orbit, centroid 11 sigma), 10161309 (step and
  slow recovery, centroid 36 sigma: pixel sensitivity drop), 4355503 (jumps in the light curve), 5024146
  (EB, depths 0 or 110,000 ppm), 3661206 (rotation-like phase curve), 5868059 (3 events, one half-depth),
  7257373 (depth scatter, secondary 42 sigma), and the weak, outlier-heavy ones 4838376, 12307455,
  11182570, 12109451, 3330643, 7021194, 4574195, 9150898 (depths 17-110 ppm, chi2 p 1e-7 to 1e-88 or
  centroid 7-12 sigma).
- Lesson for the vetter: half of these would go with "centroid sig > 6 and depth < 150 ppm" or a long-period
  check against Kepler's 372 d orbit; held until tested on the confirmed set.

## 2026-12-15 17:06 UTC: pixel and Gaia checks of the three new second signals
- KIC 7287677 24.25 d (host K04815.01 at 18.37 d): on target. Stacked pixel depth 136 +- 21 ppm (6.6 sigma),
  centroid 0.46" (1.85 sigma), PSF 1.10" (2.3 sigma); random epochs max SNR 2.2; no Gaia DR3 source within
  12", target RUWE 1.05; expected duration from the DR25 density 4.5 h = fitted 4.5 h; about 1.1 Earth radii.
  Now the lead new candidate (candidates/README.md). Runs: analysis 49596222455, 49596756336, 49597556029.
- KIC 7047824 8.47 d (host K02806.01): source looks offset (centroid 1.6" at 21 sigma, PSF 3.1" at 4.9 sigma);
  G=20.5 star at 5.2". Kept as "probably a background source", not followed.
- KIC 5631257 5.03 d, 62 ppm: the target is a Gaia multiple (RUWE 15.8, multi-peak 59%) with a G=19.5
  star at 2.0"; source cannot be told apart. Kept as weak, not followed.

## 2026-12-15 17:12 UTC: KIC 7287677 transit fit; published DR25 limits reviewed (docs/dr25_known_issues.md)
- KIC 7287677 24.25 d fit (analysis run 49598077929): 122 ppm, delta chi2 68.7 over no transit, T14 5.5 h,
  flat in b up to 0.9. The implied stellar density at b=0 is 1.25 g/cc against DR25's 2.24; the star's own KOI
  (K04815.01, same fit) gives 2.9 at b=0 and matches DR25 near b=0.35. So the new signal lasts about 20%
  longer than a circular orbit around this star allows. Possible causes: eccentric orbit, or a source other
  than the target (but the pixels and Gaia say on target). Not a failure; a point to report with it.
- Nick asked for a search of published DR25 issues. Result in docs/dr25_known_issues.md (11 items with
  sources). No unfixed DR25 bug is documented; the misses come from design choices: vetoes, a 35 h per-star
  time limit (2,497 stars did not finish), multi-planet masking (later planets lose 5.5-15.9%), 0.5 d / 15 h
  limits, harmonic removal under 3 d, strict periodicity, and Robovetter rejections (Kepler-1649 c).
- Decisions: (1) planet-host stage stays first (gated on rwk1); (2) new small check: DR25 false positives
  flagged only "not transit-like" that pass v2.2 (K01628.03, K07093.01, K02215.01 first); (3) vetter v3
  candidate rules: V-shape test (15 DR25 EB false positives pass v2.2), periods near 372 d, sensitivity-drop
  steps, each tested on the confirmed and FP sets before use; (4) find the DR25 timed-out star list.
- 17:14 UTC: rescue check done. K01628.03 and K07093.01 are already CANDIDATE in the current cumulative KOI
  table (DR25 table said false positive); K02215.01 is a 61 h, 29 Earth-radius signal: not a planet. Nothing
  new. Our "new" list already uses the cumulative table (all_known_signals.csv, 9,564 KOI rows).

## 2026-12-15 17:24 UTC: MES-targeted injections for the host stage (KR_INJ_MES), hosted vetting retired
- export_tps.py: KR_INJECT_RANDOM=1 with KR_INJ_MES=lo,hi draws a target MES per star and sets the injected depth
  to MES x (scatter of duration-long bin means, 1-day running median, per quarter) / sqrt(transits). The target
  MES is written as a sixth field of the inj line; injection_recovery.py tables recovery by target MES. Tests:
  tests/py/test_inj_depth.py (white noise within 15% of the box formula). CI 49600529544. Frozen runs unchanged.
  Host-stage plan: KR_INJ_MES=5.5,9 with KR_INJ_PMIN=1 KR_INJ_PMAX=30 on the planet hosts, KR_THRESH=6.5.
- Hosted vet run 49575936885 (v2.1) cancelled; Oracle runs vetter v2.2 from now on.

## 2026-12-15 17:47 UTC: rwk1 result: re-whitening (KR_REWHITEN=1) is not adopted
- rwk1 (vast run 49564746073) returned 247 of 1,012 stars: one machine failed its upload, the other ran out of
  time at 247 of its 506. Compared on the 174 stars that are ok in both rwk1 and the masked pilot/s20k runs
  (303 DR25 TCEs, tools/analysis/pilot_recovery.py on both):
  - later TCEs recovered: masked 6 passes 64 of 129 (49.6%); re-whitened 10 passes 54 (41.9%), 6 of them only
    after pass 6. First TCEs 170 of 174 in both.
  - MES of later TCEs found by both: 0.950 of NASA's (masked) against 0.976 (re-whitened). The MES gain is real
    but small.
  - few-event detections (<=4 events, MES >= 7.1) in passes 2-6: 397 re-whitened against 232 masked. The line
    that replaces each transit leaves artefacts that the next passes pick up as 3-4 event signals (example KIC
    10212441: passes 2-10 all spurious, MES up to 116 on 3 events with unmasked MES under 4), so the passes run
    out before the real second planet ("pass limit reached" 14 -> 44 TCEs).
- Decision: the rule in the 15:00 entry (clear rise in later-TCE recovery, no rise in non-robust detections) is
  not met. KR_REWHITEN stays off for main06-09 and no rerun of earlier KOI hosts. A better fill (transit
  cadences set as gaps for the whitener, or a fitted model subtracted) is a later research item, tested on the
  same 174 stars before any wider run.
- The planet-host sub-threshold stage goes ahead without re-whitening (masked search as in the main run,
  KR_THRESH=6.5, P <= 30 d, normal + inverted, KR_INJ_MES=5.5,9 injections), because its false-alarm control
  and injections do not depend on re-whitening. Same go/stop rule as the 16:47 entry.

## 2026-12-15 18:23 UTC: ExoMiner cross-check (docs/exominer_check.md)

- NASA's released ExoMiner has no Kepler weights, so it cannot score our new signals; we use the
  published DR25 per-TCE scores (ApJ 926, 120, Table 3) instead.
- None of our leads' new signals is a DR25 TCE, so ExoMiner says nothing about them. Leads list unchanged.
- 74 DR25 KOI false positives score >= 0.5; 32 are now confirmed, 42 still false positives, none in our 20 new passes.
- Pixel checks on the three "not transit-like" rescues: K08151.01 is off-target (false positive stands);
  K04073.01 is not significant in our light curve; K07968.01 is on target and goes on the research list
  for a per-event check against detector artifacts. No pipeline change.

## 2026-12-15 18:37 UTC: period-tiled fold kernel rejected; compiler report; Vultr NASA-path comparison started

- Compiler report (scripts/analysis/cuda_inspect.sh, sm_86 and sm_89): every production fold kernel uses
  36-50 registers with no spills, so register pressure is not what limits the fold.
- Branch cuda-tile (KR_SCREEN_TILE, shared-memory windows with cp.async) was benchmarked on Vast
  (run 49613751359: two RTX 3090s and an RTX 4080, about $1.09). Results were identical to the current kernel
  (fold, best and TCE lines, every fixture and edge grid), but it was 2-3x slower: Kepler-7 fold
  2.69 s -> 5.09-6.28 s (3090), 3.28 -> 5.89-7.65 s (second 3090), 1.58 -> 3.49-4.54 s (4080).
  DECISION: not merged; KR_SCREEN_TILE stays off. cuda-tile is kept for reference only.
- Two GPU slots vs one (same run): 11.94 -> 11.29 s, 11.19 -> 11.10 s, 6.81 -> 6.64 s (1-5%). Too small to
  change production; KR_GPU_SLOTS stays 1.
- Vultr: vultr.yml ACTION=nasa (scripts/vultr_nasa.sh, docs/vultr_nasa.md) rents one 32-vCPU CPU VM and runs
  NASA's own TPS on a list, always destroying the VM. First run nasacmp1 (run 49616557607):
  data/lists/nasa_cmp150.txt, 150 random main01 stars, price cap $8 of the $260 Vultr credit. Its results go
  into a star-by-star comparison with our main01 results (report COMPARE_STAGE).
- main06 settings are ready on vast-run (12 machines, no A4000, main settings). Launch waits until main0102r1
  and main04 finish, because the Vast balance is about $52 and the host stage is also running on it.

## 2026-12-15 20:35 UTC: vetter v2.2 completeness on injections; K07968.01 is an EB secondary (Oracle)

- Vetter completeness (vet-oracle runs 49636342060, 49636967029; docs/vetter_completeness_inj.md on
  vet-oracle-run): v2.2 with vo3's VET_ARGS on the recovered injections, injection re-applied to the light
  curve (tools/analysis/vet_inject.py), detected ephemeris: injB3 168/254 pass (66 %), injC3 157/253 (62 %).
  By period 0.2-0.3 d 33 %, 0.7-1 d 91 %. Failures: inconsistent-depths (durations < 0.75 h, 1-2 cadences)
  and secondary (duty cycle > 0.12: the phase 0.1-0.9 window overlaps the transit). Transits >= 1 h with duty
  < 0.12 pass 64/70 (91 %). True ephemeris does not help (116/254). Fix both tests before any USP stage;
  the main run's P >= 0.5 d grid is mostly outside these limits.
- K07968.01 (run 49637329394, docs/k07968_events.md): 3 events of 3.6-4.1 ppt, SNR 31-43, in PDC and SAP, on
  two CCD modules, no rolling-band bits, 30 same-channel neighbours flat at each. Not a systematic. But the star
  has 9 % deep, 21 h eclipses at BKJD 764.95 and 1189.58 (Kirk 2016 EB, P 424.615 d); K07968.01 is at phase
  0.71: the secondary eclipse of an eccentric EB. Off the research list.

## 2026-12-15 20:20 UTC: machine replacement; RunPod main06; no GPU on Vultr or Oracle
- Vast (vast-run d6225e9): scripts/vast_machine.sh replaces a machine that never starts (no offer, create failed,
  no SSH, upload failed, runner not started): same GPU, then the next offers, then RTX 4080 / 4070 Ti / 3090,
  up to 3 tries. main05 lost 4 of 12 shares to machines that never answered. Retries running: main05r1
  (10,020 stars, 8 GPUs) and main03r2 (2,175 stars, 2 GPUs).
- RunPod main06 (pilot-launch 4336ac6): the first launch failed because the pod upload had grown to 5.6 MB
  (data, plots, candidates); launch.sh now ships only src, scripts and tests/{c,octave} (0.41 MB gz).
  MAX_RATE 0.50 so secure 3090s qualify (~$0.72 per 1,000 stars); community stock was nearly empty.
- Vultr GPU: plans in stock (A16 $0.47/h, A40 $1.71/h, A100 $2.40/h; no L40S), but every create is refused with
  "maximum monthly fee limit"; the running CPU VM counts $960/month against it. Oracle: no API key in the repo;
  an A10 lists at $2/GPU-h, ~12x Vast per star, and trial GPU limits are usually 0.
- Decision (Nick, 20:01 UTC): keep the current spend setup (Vast and RunPod for the GPU search), stop
  optimising it; Oracle and Vultr do CPU work only (vetting, NASA-path comparison, analysis).

## 2026-12-15 20:45 UTC: vetter v2.3 (review of v2.2); re-vet of the 20 new passes unchanged
- MAI-2 review of v2.2 (7 findings, relayed by Nick), each checked against the code. Fixed in v2.3 (merge f77d2b4,
  CI tests 49641861700, cuda-build 49641861697): half/season checks on the clipped transits; season from each
  transit's own quarter; phase-0.5 box clipped and failing only with >= 3 windows, none holding half the signal
  (else warn ph05-sparse); unavailable checks named in warn; zero/non-finite noise = no-data; cutoffs as CLI
  options (defaults unchanged, vet_cfg column); kr_search / search_star.sh / --min-snr reject bad thresholds.
  Not taken: fixed calendar mission-midpoint split (median split kept). Seen in tests: odd-even (v2.1) is also
  unclipped and fails on one flared transit; not changed (calibrated rule, not in the review).
- Re-vet (vet-oracle run 49642733869, vo5): v2.3 and frozen v2.2 side by side on the 20 new v2.2 passes
  (KIC 7287677 and 11259686 included, search ephemerides): 20/20 pass in both, no verdict changes; 9970558 gets
  warn no-season; half_z / season_p / ph05 values move on the 6 rows with a clipped event, none near a cutoff.

## 2026-12-15 22:30 UTC: RunPod launcher redesign; review fixes on branches; glow search pilot
- RunPod startups failed because the launcher set up one pod at a time and sent the code through ~145 exec calls per pod (3+ min each, failing on some hosts). pilot-launch 46c61e1/3e283f3/605b8b9: each pod fetches the commit from codeload and cuts its own shard; all pods created at once; a pod counts once pilot_pod_run.sh writes /root/searching (after the CUDA, fold and bit-exact gates); failed / silent (20 min) / not searching (45 min) pods are replaced, unused reservation given back in the ledger; resume keeps started pods. New pods reach searching in ~3 min. RTX 4090 offers dropped: kfold_cuda_screen.cu failed to build for sm_89 on every 4090 pod (checking in CI on branch cuda-sm89).
- main06: 8 of 12 shards searching at 21:30; shards 5, 9, 10, 11 had no stock under MAX_RATE 0.50 for an hour; resumed with 605b8b9.
- Review fixes, not merged yet: inj-mes-fix 98ad131 (all 8 MAI-2 findings hold; old KR_INJ_MES injections were ~0.87x their label, so read hostJ completeness at label X as ~0.87X; injection + KR_INVERT now refused; no running arm combined them). kitty-t19-fix 304d586 (7 findings; Kepler-512 centroid still on target: away-from-neighbour shift -0.072 +- 0.058 mas vs +0.142 predicted for the neighbour, z -2.7 to -3.7).
- Glow search (research budget, branch research/glow-search 31594a9): BEER phase-curve search; recovers Kepler-76, HAT-P-7, KOI-13; 340 quiet stars give 1 real signal at z>=100 (KIC 3851707, ~42 MJ companion, not a planet). Production cut z>=100. vet_periodic v2.3 does not fail the HAT-P-7 / KOI-13 / Kepler-76 secondaries (all under the 3% cut).

## 2026-12-15 — new research direction: glow (BEER phase-curve) search
- tools/analysis/glow_search.py: non-transiting companions from reflection, beaming and ellipsoidal modulation
  (P 0.5-10 d) in PDCSAP, with coherence, harmonic, mass, reflection and rotation tests against starspots.
  Plan: docs/glow_search_plan.md; pilot: docs/glow_pilot.md (Kepler-76, HAT-P-7, KOI-13 recovered; 4 of 340 quiet
  stars pass at z >= 30, 1 at z >= 100: a coherent non-planetary binary signal). Synthetic test in CI.
- Vetter check: vet_periodic v2.3 keeps the HAT-P-7, KOI-13 and Kepler-76 occultations (secondary/transit
  0.9-2.0 % against the 3 % cut); it would fail hot Jupiters with a/R* below ~4-5 and high albedo or strong
  thermal emission. No vetter change made.

## 2026-12-16 — glow search: review fixes (MAI-2 review of 31594a9)
- glow_search.py: BEER errors from the full 4x4 covariance plus the blind phase zero's uncertainty (beaming error
  ~1.4x larger at the median z >= 100 row); Lambert-corrected ellipsoidal error; grid ends count as maxima;
  4 top + 4 separated raw maxima; family/sidelobe merge only when the weaker member does not survive subtraction
  of the stronger one's harmonics; amplitudes and covariance from a joint trend+harmonic fit; conditioning check on
  every least-squares solve; coherence and half-mission tests on both harmonics; rotation stand-in binned at 0.1 d
  (6-h bins aliased 0.25-0.5 d periods); companion labels are minimum masses; docstring no longer claims z >= 30
  is ~1e-3 false alarms per star.
- New: glow_fap.py (z -> per-star FAP from null light curves, `--fap-table`), glow_vet.py (CROWDSAP, SAP vs PDC,
  centroid, pre-subtraction spot gates; no planet claim without vet_pass). Synthetic tests for each fix in CI.
- Known systems unchanged in substance: Kepler-76, HAT-P-7, KOI-13 and KIC 3851707 recovered at the same periods,
  all pass; glow_vet passes Kepler-76, KOI-13, 3851707, HAT-P-7 centroid-inconclusive.
- The 151,734-star run (research/glow-run, code 31594a9) needs a rerun with this code, not only a rescoring
  (finding 1 can be rescored from saved rows: 336 -> ~394 passes at z >= 100; fixes 5, 6, 7, 10 and the rotation
  alias need the light curves: 14 of 48 re-run stars got a new z >= 30 row, 9 a new top row).

## 2026-12-16 07:00 UTC: main06 lost and rerun; launcher/collector fix; review-fix merges
- main06 (first try) results lost: no collect ran while its pods were alive (the scheduled collector runs about once
  a day, not every 30 min), and the 02:55 UTC collect deleted 7 exited pods without copying them. ~$15 spent for
  nothing; all 20,000 main06 stars rerun.
- Fix (pilot-launch 1766edb, same collect.sh/runpod_lib.sh/res_git.sh on pilot-collect): the launch job collects
  its own stage every 10 min until no pod is left, then dispatches the scheduled collector; pods stay up until
  collected; an exited pod is deleted only after its saved batches are compared with its shard and the rest is
  written to missing.txt; old-format or unreadable pods are never deleted; rp_pods fails closed.
- RunPod account limit is 8 concurrent GPUs: stages now run as 8 shards (PODS=8, HOURS=4.5). A5000 ($0.27/h) is
  first in the GPU order: ~480 stars/h ($0.56 per 1,000) vs a $0.50 3090 at ~730 stars/h ($0.68 per 1,000) and a
  $0.22 community 3090 (~$0.30 per 1,000). A 2,500-star A5000 shard ends ~300 stars short at 4.5 h; the shortfall
  goes to missing.txt and an r1 rerun.
- Merged into nasa-gpu after CI: kitty-t19-fix 7c0d704 (second review: null bookkeeping, null geometry, singular
  covariance, CLI checks; Kepler-512, 12166755 and 7287677 centroid numbers unchanged), inj-mes-fix 2a94f58
  (KR_INJ_MES labels from the star's own whitening, per-quarter noise, quality bits as NASA drops them; kr_search
  prints injmes lines only with KR_INJ_FILE, main search unchanged; hostJ injections were labelled ~15% high in
  MES, relabel on CPU before any completeness number is quoted), research/glow-search 9cd7752.
- Literature check of candidates (catalogues + papers; SIMBAD/VizieR down at the time): only KIC 8016222 (glow,
  5.608 d) is published (Faigler et al. 2012, BEER RV-confirmed binary, ~90 MJup). Still new: 7287677 24.25 d,
  11259686 18.52 d, 12166755 22.91 d, 10284655 single, 5868059 Q16 single (star has a DR24 TCE at 532.5 d), glow
  3851707, 6057776, 5120062, 10164866.

## 2026-12-16 07:10 UTC: main08 and main09 on Vast; Vast launcher saves as it goes
- Nick (06:51 UTC): run main08 and main09 on Vast.ai, alongside main06 (then main07) on RunPod. Search settings
  unchanged (KR_PASSES=6, KR_SES_PEAKS=30, RUN_MIN 170, MAX_RATE $0.30/h); code as on branch vast-run.
- scripts/vast_bench.sh (vast-run 33e7171) now copies finished stars off each machine every 15 min
  (COLLECT_MIN), checks each batch's sha256 and pushes to pilot-results; one final collection before the
  machine is destroyed; stars without a saved result go to missing.txt (the retry list); the wait ends 20 min
  before the 360-min job limit. Before this it copied only at the end, the failure that lost main06 on RunPod.
- main08: 20,000 stars on 12 machines (run 49739077718). main09: 9,938 stars on 6 machines (run 49739605352).
  Vast credit $44.12 after the last Vast run (Dec 15 21:53 UTC); expected cost about $16.
- 07:20 UTC: two main08 machines (hosts in China) could not reach GitHub/apt and searched nothing; their 3,334
  stars run as main08r1 (data/lists/main08_retry1.txt on vast-run, 2 machines). vast_bench.sh now skips hosts
  in China and exits 3 when setup fails, so vast_machine.sh replaces the machine. Nick (07:05-07:10 UTC):
  finish fast, small savings don't matter, consider 8-GPU machines. Not taken: the search uses one GPU per
  machine and those offers have 12 CPUs per GPU (runs use 24), so 8 single-GPU machines are faster. Instead
  main07 moves from RunPod to Vast now (12 machines, MAX_RATE $0.45/h, run 49741530847); main06 stays on
  RunPod (saving every 10 min).
- 08:12 UTC: main0809r2 (vast-run 1daaed6, data/lists/main0809_retry2.txt, 6,644 stars): main08 shares 10-11 and
  main09 shares 4-5, whose 4080/4070 Ti machines never started, on 5 RTX 3090s at up to $0.45/h.
- Live vetting (Nick, 07:15 UTC: vet each batch as it lands): branch vet-live-code, workflow vet-live.yml (push
  vet-live-run, run 49749536263): 10 hosted jobs + Oracle, RockPro64 and laptop runners claim batches of
  pilot-results through branch vet-live and run vet_periodic.py (v2.3, --min-events 3 --known
  data/known/dr25_koi_ephem.csv) on the robust candidates (rows identical to pilot_report.py's, checked on 10
  batches and in tests.yml). Results: vet-live out/<stage>/<pod>/bNNNN.csv; summary tools/analysis/vet_live_summary.py.
- 08:20-08:30 UTC (Vast balance $81 per Nick, $78.42 read at 08:24): main0809r2 cancelled after minutes (a
  cancelled run skips its Clean up step: its one live machine was destroyed by the new ACTION=destroy, vast-run
  d7cd5e7) and rerun as main0809r3 on 10 RTX 3090s (RUN_MIN 120). main06v: the last 500-1,000 stars of RunPod
  main06 shards 0, 2, 4, 5, 6 (data/lists/main06_tail1.txt, 3,300 stars; those pods would not reach them before
  their stop) on 5 Vast machines; stars searched twice are counted once. Live vetting cut to 4 hosted jobs
  (run 49752646885) because the Vast controller runs queued for hosted job slots.

## 2026-12-16 11:35 UTC — main06–09 status, retry staged (refresh)
- Saved to pilot-results: main06–09 69,292 of 69,938 stars. Missing 646: 354 main06 (the main06v share whose machine never reported), 292 main07 (rtx-4080-0 ran out of time).
- Retry list data/lists/main0607_retry1.txt (vast-run f53ebcd), stage main0607r1 on 2× RTX 3090, ACTION=offers until launched.
- Live vetting: all 426 batches vetted, 65 passing rows; 15 match older KOI/DR24/Q1Q16 signals not in the DR25 match tables (e.g. KIC 8474892 = K05520.01 FP, 9147029 = K05626.01, 10743597 = K00989). Final report must cross-match against data/known/all_known_signals.csv, not DR25 only.
- Vast credit 59.02 at 11:25 UTC; one instance left (main06v-rtx-3090-1, 0.251/h) is removed by its run's cleanup. RunPod 26.77, no pods.

## 2026-12-16 13:20 UTC — main06–09 complete, TESS check, archive lookup
- main0607r1 (vast-run 22e7c75, run 49796610812): both RTX 3090 machines saved 250 of 250 stars (machine 1 never
  reported; its share ran on replacement -7). main06–09 now 69,938 of 69,938 stars saved. vet-live picks up the
  retry batches (VL_STAGES main06v main0607r1).
- TESS cross-check (tools/analysis/tess_check.py, merged 5dfe572) on the 48 main06–09 vet passes not in any older
  catalogue (stage main0609b): 46 TESS-silent (too faint, too shallow or too long-period; all the top signals),
  KIC 9291618 (1.906 d) TESS-contradicts (expected SNR 10.3, nothing at the predicted phase), KIC 7258889 (44.84 d,
  3.5% deep) TESS-unclear: a 10-sigma dip away from the predicted phase, most likely an eclipsing binary with a
  drifted ephemeris.
- Archive lookup (archive-lookup.yml, read-only, GitHub runners; this session cannot reach the archive):
  K04815.01 on KIC 7287677 is a DR25 and cumulative CANDIDATE, score 0.848, no FP flags, 1.12 Earth radii.
  DR25 stellar: 7287677 5937 K, logg 4.56, 0.83 Rsun, 0.91 Msun, [Fe/H] -0.42. KIC 7031027 is a red giant
  (logg 1.36, 46.9 Rsun): its 250.9 d, 1,019 ppm signal would need a star-sized companion, so it is dropped.
  8056914 is a subgiant (2.25 Rsun, logg 3.69): ~5 Earth radii if real.
- 7287677 24.25 d vs K04815.01 18.37 d: ratio 1.3198 (1.0% from 4:3, super-period 598 d), not an alias; 3 of 61
  predicted transits fall within 2.5 h of a K04815.01 transit, and those carry zero weight in the pass-2 search
  and are masked in vetting. Second-pass MES 7.75, just above 7.1: best guess for why DR25 has no second TCE.
- Season scramble for TPS false-alarm runs (KR_SCRAMBLE=1, tools/season_scramble.py, branch fa-scramble): years
  Q1-Q16 reversed in yearly blocks, seasons kept, Q0/Q17 untouched. Not DR25's exact block order.

## 2026-12-16 14:00 UTC — false-alarm runs, Vast CPU machines, main merge, grid note
- False-alarm runs on 10,000 random main stars (vast-run): fainv10k (light curves inverted, ca89fc2, run
  49806460032) and fascr10k (season-scrambled, KR_SCRAMBLE=1, becbf76, run 49806979966), 8x RTX 3090 each,
  about $11 each. Batches land in pilot-results results/<stage>/; vetting on a Vast CPU machine (ACTION=cpu
  KIND=vet, run 49810084753) writes to vet-live out/<stage>. tools/analysis/false_alarm.py --vet (branch
  fa-analysis) counts robust detections and vet passes per star and gives the survey-wide expectation.
- CPU work moves off slow machines (Nick, 13:31 UTC): scripts/vast_cpu.sh rents the many-core Vast CPU offer with
  the most cores per dollar (reliability > 0.97, verified), runs glow_batch.py (KIND=glow) or vet_live.sh in
  local mode (KIND=vet, VL_LOCAL_OUT; tested on main0607r1, same rows as Oracle), and the Actions job pushes
  results every COLLECT_MIN minutes; the machine never holds a GitHub token. glowv2d runs there (run
  49809887784); glowv2c runs on 10 GitHub-hosted jobs (glow-hosted.yml, run 49810953783); glowv2b on Vultr.
- GPT-6.3 speed review of glow and vet (llm-out llm/out/speed_glowvet.md, $0.99): suggestions recorded, none
  applied yet; each needs a regression test against the current outputs first.
- PR 8 (C whitening port) and PR 4 were stacked on the old main; the same whiten.c is on nasa-gpu and is linked
  into kr_search with KR_FAST_MEX=1, so every search stage used it. nasa-gpu merged into main on Nick's go;
  main's warp-shuffle fold kernel (#7) gives way to nasa-gpu's kernel, which every stage ran.
- Note only, not built: a lattice-placed period/duration grid. Today the period grid is spaced for a fixed MES
  loss and every period is searched at every pulse duration. Placing (period, duration) templates on a 2-D
  hexagonal lattice in coordinates where the mismatch is close to isotropic (log P and log D, scaled by the
  local mismatch metric), and limiting durations at each period to the range allowed by main-sequence stellar
  densities (D roughly proportional to P^(1/3)), would cover the same worst-case MES loss with fewer templates
  (the hexagonal lattice alone needs about 23% fewer points than a square one in 2-D (covering density 1.209 vs 1.571); the duration limit saves
  more at long periods). Cost: it departs from NASA's TPS grid, so the false-alarm runs, injection recovery and
  the DR25 comparison would all have to be redone. Worth considering only for a new survey (the K2 run), not
  for this rerun.

## 2026-12-16 16:30 UTC — False-alarm test result (inverted and season-scrambled TPS runs)
- Runs: fainv10k (vast-run, run 49806460032; 8,721 stars saved, one machine stalled with ~1,250 stars undone)
  and fascr10k (run 49806979966, complete; 9,135 stars). Same search, same live vetter as main06–09. 17,856 stars.
- tools/analysis/false_alarm.py (branch fa-analysis): known-signal matches on integer period ratios only
  (1:1, 2:1..5:1, 1:2..1:5, 1% tolerance); robust detection = det, >=3 events, MES >= 7.1 with and without masking.
- Vetter passes in the noise-only runs: 6 (inverted 2, scrambled 4), none under 50 d, all at MES >= 8.5.
  Scaled to the real search (69,938 stars):
  - Under 50 d: 0 false alarms seen, 95% upper limit 11.6. Real search: 27 new passes (+10 matching known signals).
    P(>=27 | 11.6) = 8e-5. The short-period new passes are mostly real astrophysical signals (planet or not).
  - Over 50 d: 19.6 false alarms expected (95% upper 41.2). Real search: 19 new passes. The long-period new passes
    are as many as noise alone gives, so none of them is a candidate on the search alone.
- Survey-wide threshold (all 169,938 stars): tail fit gives 1 expected false alarm at MES 42; empirically below 1
  from MES 34. Both are set by long-period scrambled passes, some of which are real eclipses that survive a
  yearly scramble, so they overstate the noise. The period split is the usable result.
- Candidate consequences:
  - Under 50 d, kept: KIC 7287677 24.25 d (MES 7.75), KIC 11259686 18.52 d, KIC 12166755 22.91 d, KIC 11822200
    41.05 d. Noise-only runs produced nothing in this period range at any MES.
  - Over 50 d, downgraded to "consistent with noise": KIC 8056914 (214.8 / 303.2 / 495.5 d), KIC 4356441 (472.6 d).
  - Single transits (KIC 10284655, 5868059) are outside this test (it counts >=3 events).
- The 28 short-period new passes from main06–09 went to Kitty as Task 25 (per-star triage).

## 2026-12-16 16:45 UTC — Background-stars session's vetter notes checked (docs/note_for_duet_vetter_2026-12-16.md)
- Its --invert bug is in tools/kbonus_to_llc.py only. Our KR_INVERT (export_tps.py, used by search_star.sh via
  pod.env) works: in fainv10k, 141 detections on confirmed-planet hosts match the planet's period, but none lies within
  1 h of the real transit epoch (all are 1.4 h or more off, on the side lobes of the flipped transit). They are known-signal
  matches and the vetter skips them, as in the real search.
- vet_periodic.py issues, all confirmed in the code, none changed yet:
  1. Secondary scan (line 301) overlaps the primary when dur/P > 0.1: can only fail P < ~2 d signals; no effect on
     the candidates (all > 18 d) or on the noise-vs-real comparison.
  2. SNR cut (line 417) uses all events; snr_clip is enforced only with --kbonus and is not written to the CSV.
     9 of 65 real main06–09 passes have n_clip > 0 (7619120 3.38 d at snr 7.11 is the only one near the cut);
     none of the noise-run passes has a clipped event. No candidate is among the 9.
  3. Centroid shift averaged over quarters in detector coordinates (lines 326-345): blended EBs can pass.
     The candidates had separate difference-image checks; Kitty's Task 25 covers neighbours for the 28.
- Its vet_live.sh:128 note does not hold: VL_CACHE uses ${VL_CACHE:-...}, which also replaces an empty value.
- pilot_pod_run.sh cgroup v1 CPU fix and the faster stitch (PR #12): worth taking for future RunPod runs, after
  Nick's MAI-2 review; main06–09 is complete, so no rerun depends on them.
