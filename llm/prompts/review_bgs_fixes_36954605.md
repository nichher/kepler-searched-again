You are reviewing a fix commit range in nichher/kepler-tps-rewrite, branch vet-v24, file tools/analysis/vet_periodic.py
(a Kepler transit-candidate vetter; this part measures whether the transit happens on the target star by fitting a
sky offset from per-quarter centroid shifts and depths) and tests/py/test_vet_v24.py.

The attached patch goes from 9b012f1 to 36954605. The full file at 36954605 is attached too.

These findings were to be fixed in that range:

A. MAI-2 review of 9b012f1
 1. Offset optimizer / Hessian: silent fallback (inv(A0)) when the optimizer fails or the Hessian is not positive definite. Should become indeterminate.
 2. An indeterminate offset was not warned (one code path warns, the other does not).
 3. The code assumed Kepler's 4 seasons are 90-degree rotations with the same CD matrix; prove with real per-season WCS for an ordinary star and the two mirrored module-13 stars (7604328, 9463288).
 4. centroid-disagree compared a calibrated significance with a raw one.
 5. The null-scale calibration calibrated shift_sig, then applied it to offset_sig.
 6. The gap test did not prove that no covariance window crosses a data gap.
 7. Offset tests used an additive +0.3 arcsec tolerance and only 16 seeds at 75 %; use 50-100 seeds and a binomial bound near 90 %.

B. Extra points (DeepSeek review, checked by us)
 - Quarters for the offset fit were selected on the measured quarterly depth significance (selection bias); should use expected SNR.
 - CROWDSAP of 0 was turned into NaN.

Please answer, citing line numbers in the 36954605 file or patch:
 1. For each of A1-A7 and B: fixed correctly, partly, or not? One line each, with the reason.
 2. Any new bug the patch introduces (wrong sign, wrong units arcsec vs pixels, a null calibration that now uses the wrong statistic, a test that can pass trivially, a test that is flaky).
 3. A7: the coverage test needs >= 52 of 60 seeds inside the 3-sigma(?) region. What true coverage does this actually test for? (Binomial: P(X<52) is 0.3 % at p=0.95 and 14 % at p=0.90.) Is the threshold sensible, and what is the false-fail rate in CI?
 4. Could these changes plausibly change pass/fail or warnings for real candidates, and in which direction (more centroid-indeterminate? fewer offset warnings?)
 5. Anything still to fix before merging, by severity (high/medium/low). Be concrete and brief.
