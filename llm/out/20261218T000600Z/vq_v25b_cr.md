## Re-review: vet_periodic v2.5

### Fixes check (TTV depth test, occultation allowance)

Both fixes look correct and complete:

- `event_shifts`/`loo_median` (L235–264): symmetric grid including 0, LOO median prevents self-noise window-picking, coverage guard `k >= 0.5*nin`, significance-based pick, `dm0 > depth > 0` re-measured-depth guard, and floor `(0.15*dm0)` — all sound. Guards chain correctly so any failure leaves `chi2_p_ttv` NaN → `inconsistent-depths` fail (fail-safe). `np.mean(edge)` is only evaluated after `len(dt) >= 8` short-circuits (L604) — no empty-array issue.
- Spearman with `alternative='greater'`, `ptp` guard, constant-shift → 1.0 (L591–592): correct; a constant offset doesn't scatter depths, so denying the warning there is right.
- Occultation allowance (L674–678, L910–917): overflow guard correct (`x/tday < 700`, `tday > 0`); physics (reflected `(R*/a)²·A_g`, thermal `B(T_day)/B(T*)`) checks out and is an upper bound capped at 0.1; `kbonus` respects it (L973); rows without `occ_max_frac` keep v2.4 verdicts (tested, L120, 132–136).

### Findings

**Should-fix 1 — `sec_sig_scan` crashes with one scan window (L662–665).** `sp = np.array(scan)` with `len(scan) == 1` gives shape `(2,)`; `sp[:, 0]` raises IndexError, the candidate errors out in `main()` and becomes `fails='error:…'`. Reachable when `dur/P > ~0.4` or gaps drop windows below `k >= nin`. Fix: `if np.isfinite(best[2]) and len(scan) >= 2:`.

**Should-fix 2 — the `sec_sig_scan ≥ 4` null is not calibrated (L657–669, L945).** This is the substantive problem:
- `best[0]` is the **maximum** over N windows (N ≈ 170–400 depending on P; step `max(dur/P/2, 0.002)`). Under a pure-noise null, `(max − median)/MAD` is *always* positive with expectation ≈ 2.5–3.5, and P(stat ≥ 4) ≈ N_eff·3×10⁻⁵ ~ **10⁻³ per candidate** — worse for long periods (more windows). The 50 % overlap of adjacent windows correlates neighbours (N_eff ≈ N/2) but that only mildly reduces this; heavy-tailed/red-noise scan distributions make it worse, not better.
- The depth-ratio gate `sec_depth > 0.2·depth` is **no protection** for high-SNR, many-transit candidates: a 4σ noise window has depth ≈ 4·sig1, while 0.2·depth = 0.2·SNR·sig1/√n_tr ≈ 0.24·sig1 at SNR 12, n_tr 100 — the ratio is exceeded trivially. Only the 4-MAD cut stands between a real planet and a `secondary-local` fail.
- Fix (pick one or combine): (a) calibrate empirically — you already fold NULL_PHASES (L544–556); compute the same scan statistic on those null folds and require the secondary to exceed the null scans' maximum; (b) make the cut N-dependent (~median + max(4, √(2 ln N_eff)+1)·MAD); (c) require the secondary to be significant in both mission halves — a noise window won't split-half replicate. And add a FA test: N seeds of `_red(lc_with(...))` with **no** `sec`, assert `'secondary-local' not in fails` (currently only the positive case is tested, diff L175–178).

**Should-fix 3 — unmasked sibling at a commensurate period.** A sibling with P₂ ≈ 2P (or any period that folds to a fixed phase) lands at one phase in the fold and reads as a "secondary". v2.4's 5σ/3 % rule already had this blind spot without `--known`; `secondary-local` extends it to 3σ. Not fixable cheaply — document it and note that `--known` is required for this fail to be trusted, or downgrade `secondary-local` to a warning when `n_other == 0` and no `--known` was supplied.

**Nit 4** — `not occultation_ok(o)` at L946 is dead logic: `occultation_ok` requires `sec_depth ≤ occ_max_frac·depth ≤ 0.1·depth`, which contradicts `sec_depth > 0.2·depth`. Harmless (defensive); fine to keep with a comment.

**Nit 5** — edge-guard denominator mismatch (L588 vs L597–604): `np.mean(edge)` is over all finite shifts, but the re-measurement uses only transits with a finite LOO median. Also a genuine TTV with amplitude > half-duration pegs shifts at the edge and is denied the warning — conservative direction, but worth a comment.

**Nit 6** — `cons.sum() >= 8` needs 9 consecutive covered transits; a candidate with exactly 8 transits can never earn the TTV warning even with perfect TTVs. Acceptable; document.

**Nit 7** — phase curves are *not* a threat: a smooth sinusoid (ellipsoidal/beaming, coherent in the fold) has (max − median)/MAD ≈ 1, far below 4, and its adjacent low windows inflate MAD. Worth stating in the docstring since reviewers will ask. The exclusion `dph > dur/P` correctly removes every window sharing cadences with the secondary window (overlap begins at |Δφ| < dur/P), so signal leakage into the reference set is nil — the remaining issue is only the uncalibrated max (Should-fix 2).

**Nit 8** — `occultation_ok` uses `o['duration_h']`, which is rounded to 2 dp at L511; the near-0.5 window and `dh` inherit the rounding. Negligible; alternatively store the unrounded duration.

**Nit 9** — header docstring (L61–64, verdict criteria) not updated for the v2.5 rules (`secondary-occultation`, `secondary-local`, `inconsistent-depths-ttv`).

**Nit 10** — an EB with a ≤ 10 % secondary at exactly phase 0.5 on a short-period system is warned, not failed — acknowledged in the comment (L936–937), but consider a warning name that doesn't imply "planet occultation" as the conclusion, or ensure the plot flags it.

### Verdict

The v2.5 fixes (1) are correct and complete. The new `secondary-local` rule has the right motivation and correct geometry (exclusion, scan, depth/phase gates), but its threshold sits ~1 MAD above the pure-noise expectation of an uncalibrated extreme-value statistic, with no noise-only test — quantify the FA rate on injected noise and calibrate against the existing null folds (or add a split-half requirement) before shipping; fix the `len(scan)==1` crash regardless.
