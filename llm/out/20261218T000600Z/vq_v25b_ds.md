Ranked findings (line numbers refer to `vet_periodic_v25.py` unless noted):

## Blocker

1. **`secondary-local` null is not a calibrated significance: it compares the maximum of the scan to the MAD of the same scan (`:661-669`, cut at `:907`, applied `:945-947`).**
   - `best[0]` is the maximum over ~20-400 phases; `median/MAD` of the other phases estimates the marginal width of one phase, not the distribution of the maximum. Adjacent windows overlap by half when `step=dur/(2P)`, so they are correlated; for long periods `step=0.002 > dur/P`, so windows are effectively independent and the look-elsewhere penalty is maximal. Even for Gaussian independent windows, `N≈400` gives `P(max z ≥ 4) ≈ 1.3%` per row; `N≈100` gives ~0.3%. Red noise/phase curves make the tail worse. Since the rule only needs `sec_depth > 0.2 depth`, a low-SNR planet (`SNR<20`) can satisfy the depth condition with a 4σ random dip.
   - Fix: either compute the null distribution of the **maximum** statistic (phase-shift/null-epoch or scrambled-light-curve replicates) and use an empirical family-wise threshold, or apply an explicit trials correction, e.g. `zcut = norm.isf(alpha / N_eff)` (≈4.3-4.6 for `N_eff=100-400` at `alpha≈1e-3`), and raise `SEC_SCAN_CUT` accordingly. Add a no-secondary red-noise/planet false-alarm test; currently tests only plant a secondary (`tests/py/test_vet_v25.py`, diff lines ~154-178).

2. **No empirical false-alarm check on real planets / red-noise nulls.**
   - The only scan test is a planted eccentric secondary in red noise. The rule is explicitly aimed at red-noise stars (`null_chi2red≈13.8`), where the scan distribution is correlated and heavy-tailed. Before making this a fail rule, measure its rate on confirmed planets (especially low-SNR and high-`null_chi2red` rows) and on phase-shifted/inverted controls.
   - Fix: require a validation gate; if the rate is non-negligible, raise threshold or restrict to cases with strong independent evidence (e.g. secondary seen in multiple transits, not one event).

## Should-fix

3. **Unmasked sibling/known signals can drive `secondary-local` (`other_mask :206-216`, `--known` only loaded at `:1141-1145`).**
   - `other_mask` is applied before the scan, but only if `--known` is supplied; default `known={}`. A known/unknown sibling transit at a fixed phase in the candidate fold can produce `sec_depth>0.2 depth`, `sec_sig>=3`, and `sec_sig_scan>=4`. `other_mask` also skips entries at 2×/1/2×/3×/1/3× period, so a known signal at 2P is not masked.
   - Fix: make `--known` mandatory in production or propagate known phases into the secondary scan; at minimum warn when `n_other==0` and no known list was supplied. For the 2P/3P alias skip, only skip when the epoch is consistent with the candidate ephemeris, not by period ratio alone.

4. **No single-event / few-event guard for the secondary dip (`:642-655`, `:945-947`).**
   - The primary transit has `max_frac`, `n_tr`, and clipping; the secondary scan has none. For long-period candidates with few transits, one glitch or one bad transit can dominate the box and trigger `secondary-local`.
   - Fix: measure the secondary per transit (as `event_depths` does for the primary), require ≥`min_events` secondary windows and no single window holding, say, ≥50% of the secondary signal; otherwise warn/downrank rather than fail.

5. **TTV coherence p-value uses overlapping consecutive pairs as if independent (`:587-592`).**
   - `(sh_i, sh_{i+1})` pairs share `sh_{i+1}`; `spearmanr` assumes independent bivariate samples. The p-value is not calibrated for a lag-1 autocorrelation test. This affects rescuing `inconsistent-depths` to a warning.
   - Fix: use a permutation/block-shuffle null for the lag-1 rank correlation, or use the standard lag-1 autocorrelation null `N(-1/N, 1/N)` / circular permutation.

6. **Linear timing drift (wrong period) can mimic TTV and be rescued (`:587-592`, `:604-617`).**
   - A monotonic drift gives a strongly positive Spearman lag-1 p and re-centring deepens the depth, so a slightly wrong period can turn `inconsistent-depths` into `inconsistent-depths-ttv`. That is a warning, not a fail.
   - Fix: detrend/remove a linear timing term before the coherence test, or require curvature/non-monotonic timing (e.g. compare linear vs constant-period fit), or label linear-drift separately as `period-refine` rather than TTV.

7. **Occultation thermal bound assumes a fixed 5800 K star (`:670-678`).**
   - `ra²` is the dominant term, but the thermal term is not an upper bound for hotter Kepler stars; a real occultation around a hotter star can be underestimated and fail the secondary rule.
   - Fix: use the candidate/star `Teff` if available, or use a conservative upper `Teff` (e.g. 6500-7000 K) for the bound; document that it is an upper envelope.

8. **Secondary scan phase step can miss narrow signals at long periods (`:643-647`).**
   - Step is `max(dur/P/2, 0.002)`. When `dur/P < 0.002`, the grid step exceeds the box width, so a secondary between grid points is missed or measured off-centre. This is pre-existing, but `secondary-local` depends on it.
   - Fix: for long periods use a sliding/FFT or hierarchical scan with step ≤ `dur/P`, or at least evaluate the maximum over a window of phase offsets rather than a sparse grid.

## Nits

9. **`loo_median` refuses to compute a neighbour median when the transit’s own `sh[i]` is NaN (`:255-264`).**
   - The re-measured timing should be available from neighbours even if that transit’s own shift search failed; only the coherence test needs `sh[i]`. This can unnecessarily reduce the 80% re-measured fraction.
   - Fix: compute `y[i]` whenever finite neighbours exist; keep `sh[i]` finite mask separately for `cons`.

10. **`edge` fraction is averaged over all finite `sh`, not only transits that enter `dt` (`:588`, `:604`).**
    - Minor; use the same mask as the re-measured transits.

11. **`sec_depth_ppm > 0.2 * depth_ppm` has no finite/positive-depth guard (`:945`).**
    - Normally caught elsewhere, but make the guard explicit (`np.isfinite(depth_ppm) and depth_ppm>0`).

Overall: the TTV and occultation changes are mostly correct in mechanics; the main blocker is that `secondary-local` treats a look-elsewhere maximum as a local robust z-score and has no real-planet false-alarm validation.
