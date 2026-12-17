You are an independent senior reviewer (time-series astronomy, transit search statistics, numerical Python).
Find real problems; do not pad the list. Every finding needs: severity (critical / high / medium / low), file and
line numbers (listings are numbered), what goes wrong and when (a concrete scenario), and the smallest fix. Say
"verified correct" briefly for parts you checked and found right. If unsure, say what test would settle it.

## Context
An amateur re-search of NASA Kepler long-cadence light curves (PDCSAP) for "unusual" transits. This review covers
the step after the pilot (the pilot code odd_transits.py was reviewed already; only re-check it where the new code
depends on it):
1. Full comet search: odd_batch.py ran the lopsided comet-template search (odd_transits.run_comet) over ~200,000
   stars on GitHub runners (odd-hosted.yml), real and flux-flipped (f -> 2-f) light curves, writing every dip with
   SES >= some floor. odd_comet_summary.py removes times where many stars dip at once (spacecraft effects), labels
   dips that sit on known transits/eclipses, and counts stars real vs flipped (summary.txt is its output).
   odd_comet_shortlist.py applies the same cuts to real and flipped dips. odd_comet_vet.py measures and plots the
   strongest; classes.csv is the by-eye sorting of the 90 dips with SES >= 50.
2. A full-period (1-300 d) false-alarm test for the timing-wobble searches: odd_fap.py computes z-score period
   spectra (plain fold "lin" and wobble-tolerant fold "tol1") on quiet stars, real and flipped, and odd_fap_table.py
   sets the 99% threshold from them and re-scores planted planets.

## Task
Check for bugs and for any claim in the "Full comet run (Dec 17)" section of the write-up that the code and
summary.txt do not support. In particular: the shared-time (bad bin) cut and whether it is applied the same way to
real and flipped; the known-signal phase match (period/epoch units, EB secondary at phase 0.5, duration window);
the real-vs-flipped counting (per star vs per dip; stars with both); the shortlist's symmetric cuts; the vet
depth/duration measurement; odd_fap.py's z-score normalisation across 1-300 d and whether it is comparable to how
the planted-planet scores were computed; odd_fap_table.py's pooled quantile and how it is applied per method.
Also say whether calling KIC 5125633 and 9413755 "most likely bigger than Jupiter" follows from depth and the
catalogue star radius, and whether anything in the write-up overstates what was found.
