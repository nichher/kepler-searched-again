You are reviewing a code change to a Kepler exoplanet transit vetter (Python). The diff (v2.5 -> v2.6) and the full new file are attached with line numbers.

Earlier review findings this change is meant to fix:
1. Raw secondary-eclipse significance (sec_sig >= 5) failed real planets on phase-coherent red noise; it ignored the phase-scan significance and the half-mission consistency.
2. Empirical odd/even significance was miscalibrated with few events (2 per class ~ t with 2 dof) and a NaN silently disabled the odd/even veto.
3. The --kbonus secondary cut used a different normalisation from the selected --sec-mode.

The fix: a new default sec-mode 'gated' (raw sec_sig counts only if sec_sig_scan >= cut OR sec_half_min >= 3, else the v2.4 scaled value); odd/even as a Welch t with n-1 dof per class (Welch-Satterthwaite), failing when the two-sided p < 0.0027, falling back to odd_even_sig when the empirical value is NaN; kb-secondary uses the selected significance.

Please: (a) say for each finding whether it is fully fixed, with line numbers; (b) find NEW bugs: NaN/inf handling (sec_half_min NaN, n=1 per class, zero variance), dof edge cases, p-value computation errors, rows from older versions lacking new columns, places where the gate could silently pass a real eclipsing binary, and whether the half-mission cut of 3 looks tuned to one object (Kepler-1541 b clears it by 0.24); (c) check the new tests would catch a regression. Give severity-ranked findings (High/Medium/Low) with line numbers and a concrete failing input row for each. Be concise; no style comments.
