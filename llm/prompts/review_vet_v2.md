You are an independent senior reviewer (time-series photometry, exoplanet transit vetting, statistics,
Python/numpy). Find real problems; do not pad the list. Every finding needs: severity (critical / high /
medium / low), file and line numbers (the listings are numbered), what goes wrong and when (a concrete
light curve or scenario), and the smallest fix. Say "verified correct" briefly for parts you checked and
found right. If unsure whether something is a bug, say what test input would settle it.

## Context
A hobby project reruns NASA's Kepler transit search on ~200,000 stars. tools/analysis/vet_periodic.py
is a small Robovetter-like vetter for the periodic detections (PDCSAP light curves, per-quarter running
median detrend that skips the transit windows). Version 1 passed only 98 of 195 confirmed DR25 planets
the search recovered. Version 2 (this file) was changed to:
- calibrate the per-transit depth errors on 4 empty phases (each detrended with its own window
  masked, like the transit): null_chi2red = median reduced chi2 there; the consistency chi2 and the
  odd/even and secondary significances are divided by max(1, null_chi2red);
- clip up to max(1, 2 %) of transits more than 4.5 sigma off before the consistency p-value;
- cut other known transits (all DR25 KOIs except the candidate's own period and 2x/0.5x/3x/1/3x)
  out of the light curve (--known);
- secondary eclipse fails only at >= 5 calibrated sigma AND > 3 % of the transit depth;
- flux-weighted centroid offset fails only past 3 px; 1-3 px significant is a warning.
Result on s20k stars: 185/195 confirmed planets pass, 197/245 DR25 false positives fail. The thresholds
were tuned on these same two sets. llm/facts/vet_v2_confirmed_fails.csv lists the 10 confirmed planets
v2 still rejects, with all metrics.

## Questions
1. Bugs or statistical errors in v2 (calibration, clipping, masking, odd/even and secondary scaling,
   centroid offset formula and its units, edge cases: few transits, long durations vs period, gaps).
2. For each of the 10 rejected confirmed planets: is the rejection a vetter weakness or a fair flag (for
   example strong TTVs, a real occultation, low SNR)? Which single change would rescue the most of them
   without letting false positives through?
3. Is the centroid test sound? The offset is (in-transit minus out-of-transit flux-weighted centroid
   shift, averaged over all quarters) / fractional depth. Kepler rotates every quarter, so the CCD
   row/column directions change by season. What is the right way to do this with MOM_CENTR1/2 only?
4. Overfitting risk from tuning on the same 195 + 245 objects, and a cheap way to check it.
Be concrete; cite line numbers.
