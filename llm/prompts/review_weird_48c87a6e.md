You are reviewing a small pilot of a "weirdness search" over Kepler long-cadence light curves: find stars whose
light curves look like nothing ordinary (Boyajian's-star-like dimming, disintegrating planets, exocomets,
self-lensing pulses, heartbeat stars, supernovae in background galaxies), while throwing out instrument effects.
Four attached Python files (line-numbered):
- weird_fetch.py: downloads *_llc.fits from STScI's public S3 mirror, caches TIME, PDCSAP, SAP, SAP_QUALITY, quarter.
- weird_features.py: glitch filter (quality bits, 0.5 d after gaps, lone single-cadence outliers, per-quarter
  normalisation) then about 20 features per star, a periodic model (Lomb-Scargle + fold), residual dip/brightening
  events, SAP-vs-PDC check per event, per-quarter ramp check.
- weird_score.py: rank-normal transform fitted on the random reference sample, isolation forest + "three most extreme
  features" score, a shared-moment Poisson test (the same time in many stars = spacecraft), categories.
- weird_plot.py: review figures.

Please check, citing file:line, and rank each finding high/medium/low:
1. Correctness bugs: off-by-one, wrong sign (dip vs brightening), wrong units (days vs cadences, ppm vs fraction),
   arrays misaligned after masking, quality bitmask errors (Kepler SAP_QUALITY bit values), NaN handling.
2. The event finder `events()` and its merge step: can it miss long dips (days) or split/merge wrongly? Is the
   threshold (larger of point-to-point noise and residual MAD) sensible?
3. The periodic model: is subtracting a binned fold at the best of the 3 strongest Lomb-Scargle peaks (and twice
   each) a sound way to remove ordinary periodic variability? Any way it can absorb a real aperiodic event?
4. The shared-moment test: is the Poisson local-rate comparison right (window widths, counting each star once,
   excluding the star itself)? Could it wrongly flag a real event, or miss a spacecraft event?
5. The SAP-vs-PDC check (`sap_ratio`): is the logic sound for flagging events made by PDC cotrending?
6. Scoring: is fitting the transform and isolation forest on the random sample only (answer-key stars excluded) done
   correctly, and are the percentiles of answer-key stars against that sample computed correctly?
7. Anything that would make a full run over ~200,000 stars fail or be very slow.

Be concise; no praise; no restating the code. If a point is fine, say so in one line.
