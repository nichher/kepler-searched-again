# Correctness review: deep TESS check of Kepler transit signals (tess_deep.py)

Context: we reran a Kepler transit search and have ~50 new transit-like signals of interest (periods 0.6-495 d,
depths 25-45,000 ppm, Kepler magnitudes 10-15). tess_deep.py asks, for each signal, whether TESS (2019-2026, about
10-13 sectors over the Kepler field; 30-min, 10-min and 200-s FFIs; some stars have SPOC 2-min) backs it, rules it
out, or cannot test it. It refits the Kepler ephemeris with a box grid to get a posterior on (period, mid-time),
carries it forward ~8 years, stacks TESS data at the predicted times over that posterior, and computes a Bayes
factor of "transit of the Kepler depth" vs "no transit", with null ephemerides for a false-alarm rate, injections
for sensitivity, and a depth limit. The docstring explains the verdict rules. The test file shows synthetic cases.

What I want (correctness and statistics, not speed):
1. Anything that would make a verdict wrong: especially (a) the ephemeris uncertainty being underestimated or
   mis-propagated (covariance sign, the reference epoch, the x1.5 inflation, the grid-step floor), (b) the stacked
   error per transit (sector box noise x sqrt(n_expected / n_in)) being too small or too large, (c) the Bayes
   factor and depth limit (Gaussian likelihood on stacked depth per grid point, averaged with prior weights),
   (d) the null test (phase offsets 0.15-0.85 P; period offsets when the phase is lost) not being a fair null,
   (e) injections done after detrending (masked windows) being optimistic, (f) dilution handling (our FFI apertures
   are divided by a TIC/Gaussian-PRF dilution factor; SPOC/TESS-SPOC PDCSAP are taken as already corrected).
2. Bugs: off-by-one in cycle ranges, time systems (Kepler BKJD, TESS BTJD, both converted to BJD-2400000.5),
   WCS pixel convention in the TESScut cutout (ext 2 header), sorting/masking mismatches, chunking in stack().
3. For the single-transit period scan: is the Kepler exclusion rule (SNR >= 7 of another transit with >= 50%
   coverage) and the TESS per-period Bayes factor sound?
Give each issue: severity (wrong verdicts / biased numbers / cosmetic), the line, and a minimal fix as a unified
diff against llm/facts/tessdeep/tess_deep.py. At most ~10 issues, most serious first. Say plainly if something is fine.
