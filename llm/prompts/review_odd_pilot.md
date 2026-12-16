You are an independent senior reviewer (time-series astronomy, transit search statistics, numerical Python).
Find real problems; do not pad the list. Every finding needs: severity (critical / high / medium / low), file and
line numbers (the listings below are numbered), what goes wrong and when (a concrete input or scenario), and the
smallest fix. Say "verified correct" briefly for parts you checked and found right. If unsure, say what test would settle it.

## Context
A pilot for an amateur re-search of NASA Kepler long-cadence light curves (PDCSAP, 29.4-min cadence) for
"unusual" transits: (1) timing-wobble planets (TTVs) via QATS (Carter & Agol 2013) and a wobble-tolerant fold
(each transit's single-event statistic max-filtered over +-k cadences before a strict fold); (2) circumbinary
planets via single-event lists after masking the binary's eclipses; (3) lopsided comet/dust dips via a comet-shaped
template versus its mirror. Controls: quiet stars, flux-flipped light curves (f -> 2-f), ordinary eclipsing binaries,
and planted (injected) planets. Nothing here claims a planet.

## Task
Review tools/analysis/odd_transits.py, odd_pilot.py and docs/odd_transits_pilot.md for bugs and for any claim the
data doesn't support. In particular check: the SES/depth normalisation; QATS DP and backtrack correctness; the
z-score normalisation of period spectra and whether thresholds from a narrow period window are applied fairly
across methods; the injection (depth scaling to target MES, transit-time model, inversion of controls); eclipse
masking on flipped curves; edge handling; and every number or claim in the write-up against what the code does.
odd_inj2_table.py produced the planted-test tables.
