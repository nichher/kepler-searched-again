You are an independent senior reviewer (time-series photometry, gravitational microlensing, numerical
Python). Find real problems; do not pad the list. Every finding needs: severity (critical / high /
medium / low), file and line numbers (the listings are numbered), what goes wrong and when (a concrete
input or scenario), and the smallest fix. Say "verified correct" briefly for parts you checked and found
right. If unsure, say what test would settle it.

## The pilot
A feasibility pilot, part of a Kepler transit-search rerun project:
1. microlens_search.py searches one Kepler long-cadence light curve (PDCSAP + SAP, 17 quarters) for
   single, symmetric brightenings shaped like point-lens microlensing events (2 h to ~11 d wide). It
   matched-filters a bank of exposure-averaged point-lens templates with a local quadratic baseline fit
   per cadence (FFT correlations), normalises each template's z by its robust scatter, merges peaks,
   then vets the top few: unique (no similar-width repeats), symmetric (an asymmetric fit is not much
   better), present in SAP at a similar size, away from gaps, enough coverage. A dip-side control runs
   the same vetting on the flipped light curve. Injections of point-lens events measure recovery.
2. microlens_batch.py runs it over many stars (download, search, delete). microlens_summary.py merges
   results, flags times when many stars brighten at once (spacecraft systematics), and tabulates passes
   vs the dip-side control and injection recovery.
3. ogle_pilot.py downloads OGLE-IV Early Warning System photometry for published microlensing planet
   hosts and random OGLE events, fits a point-lens model with blending, rescales errors, and scans the
   residuals near the peak for a short planet-like bump or dip (delta chi2), to see whether a simple
   anomaly scan separates known planets from random events.

Questions beyond bugs: (a) is the matched filter / baseline / normalisation statistically sound, and is
anything biasing recovery (exposure averaging, edges, gaps, normalisation by MAD)? (b) do the vetting
rules reject real microlensing events, or pass common Kepler artefacts (sudden pixel sensitivity
dropouts, rolling-band, thermal settling after safe modes, flares, asteroid crossings)? (c) in
ogle_pilot.py, is the PSPL fit with blending well posed, and is the anomaly scan's delta chi2 a fair
comparison between planet hosts and controls (selection effects, error rescaling, window)?
