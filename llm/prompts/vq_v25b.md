Re-review of a Kepler vetter change (tools/analysis/vet_periodic.py v2.4 -> v2.5; full diff and file attached, line-numbered).
Since your last review: (1) fixes to the TTV-aware depth test (consecutive-pair Spearman with alternative='greater',
leave-one-out neighbour median timing, symmetric grid, significance-based pick, depth-increase / coverage / edge guards,
floor from re-measured depth) and to the occultation allowance (no 3-sigma margin, half-duration phase window, overflow
guard, kbonus respects it); (2) NEW rule 'secondary-local': sec_sig_scan = (secondary box significance - median of the
other scan phases) / (1.4826 MAD), windows within one duration of the secondary excluded; fails when sec_depth > 0.2 x
depth, raw sec_sig >= 3, sec_sig_scan >= 4 and not an allowed occultation. Motivation: Kepler-1541 b, an EB refuted by
Gaia DR4, secondary at phase 0.632, 38 % deep, raw 7.2 sigma but 1.9 sigma after division by sqrt(scale=13.8).
Check whether the fixes are correct and complete, and scrutinise secondary-local: is the scan null valid given that
adjacent windows overlap by half (correlated), look-elsewhere over hundreds of phases, unmasked sibling planets or
known signals (--known masks them), phase curves / ellipsoidal variation, and its false-alarm rate on real planets.
Rank findings (blocker / should-fix / nit) with line numbers and concrete fixes. Be concise.
