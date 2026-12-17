You are reviewing a change to a Kepler transit vetter (tools/analysis/vet_periodic.py, v2.4 -> v2.5). The diff and the full
new file are attached (line-numbered). Two rules change:

1. TTV-aware depth test. Where the linear-ephemeris per-transit depth chi^2 test fails (chi2_p_clip <= 1e-3), each
   transit's deepest one-duration box within +-0.5 duration is found (event_shifts), the shifts are smoothed by a 7-transit
   running median, depths re-measured at the smoothed times, and the same 15 % floor / empty-phase calibration / 4.5-sigma
   clip applied (chi2_p_ttv). ttv_coh_p = one-sided p of the lag-1 Spearman correlation of the raw shifts. If chi2_p_ttv >
   1e-3 and ttv_coh_p < 1e-3 the 'inconsistent-depths' fail becomes the warning 'inconsistent-depths-ttv'.
   Goal: confirmed TTV planets (Kepler-50, Kepler-247) stop failing; eclipsing binaries / blends with varying depths must
   not start passing.
2. Occultation allowance. occ_max_frac = min(0.1, (R*/a)^2 + Planck(650 nm, T_day)/Planck(650 nm, 5800 K)) with R*/a = pi
   T/P and T_day = 5800 sqrt(R*/a) (2/3)^(1/4). A significant secondary (old rule) within one duration of phase 0.5 that is
   not deeper than occ_max_frac x depth by 3 sigma warns ('secondary-occultation') instead of failing. Goal: Kepler-10 b
   (0.84 d) passes; EB secondaries keep failing.

Review for: correctness bugs (indexing, NaN handling, units, sign conventions, phase wrap, edge cases with few transits or
gaps), statistical flaws (look-elsewhere bias from per-transit max-picking, whether the coherence test can be fooled by
systematics such as quarter-dependent detrending, whether the allowance is physically sound and conservative), ways an
eclipsing binary or blend could now pass, interaction with older rows (--legacy-rows) and with --kbonus, and test gaps.
Rank findings by severity (blocker / should-fix / nit), cite line numbers, and propose concrete fixes. Be concise; do not
restate the code.
