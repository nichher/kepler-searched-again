## Blockers

**1. The occultation allowance is too generous and lets shallow-secondary EBs/blends pass** — lines 640–643, 884–896.  
The rule can reclassify *any* secondary within `±dur/P` of phase 0.5 and within `occ_max_frac*depth + 3σ` as a warning, with `occ_max_frac` capped at 0.10. The EB test only covers a 40 % secondary (`60/150`), so a 5–9 % secondary near phase 0.5 is not tested. Example: a short-period EB with a cool M-dwarf secondary can have secondary/primary depth ~5–10 % while the primary depth is <50,000 ppm; odd/even is unchanged, `ph05_frac` (~0.05–0.10) is below the antiphase cut, and a shallow secondary can now only warn.  
The bound is also not physically conservative in the false-positive direction: it adds reflected light at geometric albedo 1 to zero-redistribution dayside thermal emission, two mutually inconsistent extremes; uses fixed 5800 K and 650 nm; and derives `R*/a` from the observed box duration, which is inflated for long/grazing/eccentric/blend events.  
**Fix:** treat the 5–10 % range as indistinguishable by depth alone; require an additional discriminator or tighten the cap. At minimum use actual stellar `TEFF`, realistic albedo/redistribution, avoid summing incompatible maxima, and add an EB test with a 5–9 % secondary near phase 0.5.

**2. The TTV coherence test can be driven by quarter-block systematics** — lines 572–598, 897–903.  
`ttv_coh_p` is the lag-1 correlation of raw max-picked shifts along transit number. Quarter-dependent detrending, crowding, or aperture changes make the selected “deepest box” offset have the same sign for consecutive transits within a quarter, producing a strongly positive lag-1 correlation and `ttv_coh_p < 1e-3` without real TTVs. Re-measuring depths at those biased shifts can then absorb quarter-level depth offsets, making `chi2_p_ttv` pass as well. There is no null-phase calibration of the coherence statistic.  
**Fix:** calibrate the same shift/coherence statistic at empty phases or against per-quarter shift means; reject TTV rescue if a per-quarter depth-offset model alone makes the depths consistent; add a quarter-dependent detrending/depth systematic regression test.

## Should-fix

**3. `expm1` can overflow or divide by zero for long-period/short-duration inputs** — lines 640–643.  
For very small `ra`, `x/tday` can exceed ~709 and `math.expm1` raises `OverflowError`; `ra == 0` gives division by zero. A candidate then becomes `error: ...` instead of a vetting result.  
**Fix:** guard `ra <= 0`, and compute the thermal ratio in log space or return 0 when `x/tday` is large.

**4. The lag-1 pairing is wrong across gaps/NaNs and impossible with 8–11 finite shifts** — lines 575–579.  
`sh[ok]` compresses NaNs and missing transits, so `sh[ok][:-1]` can pair non-consecutive transit numbers as if lag 1. Also with `ok.sum() == 8` the maximum possible `rho=1` gives `z=sqrt(6)=2.45`, so `p` can never be `<1e-3`; 8–11 transits can never pass the TTV coherence test.  
**Fix:** form pairs only where `np.diff(ns) == 1`, use the actual pair count, and either require ≥12 coherent pairs or use a small-sample/permutation p-value.

**5. TTV depth errors reuse the linear-ephemeris floor** — line 589.  
`wt` uses `floor = 0.15*abs(depth)` from the smeared linear fold. For large TTVs the linear depth is biased low, making the floor too small and `chi2_p_ttv` unnecessarily fail.  
**Fix:** compute a TTV-specific floor from the weighted mean of `dt` after re-measurement.

**6. `event_shifts` grid is asymmetric and max-picking ignores coverage** — lines 236, 243–247.  
`np.arange(-smax, smax+1e-9, CAD)` starts at `-smax` but usually omits `+smax` and often `0`, biasing shifts negative. Also `dd = -rr[m].mean()` ignores `m.sum()`: a window with 50 % coverage has larger noise and can win the maximum over a full-coverage window.  
**Fix:** build a symmetric grid explicitly and compare shifts by depth significance (e.g. `dd*sqrt(k)`) or require comparable coverage across candidate shifts.

**7. `--kbonus` defeats the occultation allowance** — lines 921–922.  
When the new branch only warns `secondary-occultation`, `'secondary' not in f` is still true, so `--kbonus` adds `kb-secondary` for the same secondary.  
**Fix:** suppress `kb-secondary` when `secondary-occultation` is accepted, or apply the same allowance inside the KBonus cut.

**8. `running_median` does not match its documented “k nearest entries” behavior** — lines 251–257, 580–584.  
It uses a fixed index window, skips NaNs inside it, and at edges uses fewer than 7 points; it also fills an index whose own shift is NaN from neighbors, and that fabricated shift is then used for re-measurement and `ttv_rms_min`.  
**Fix:** either mask transits with non-finite raw shifts or implement a true nearest-finite window; document edge behavior.

**9. `sec_phase` is rounded before the near-0.5 test** — lines 635, 888–889.  
For long periods `dur/P` can be smaller than the 0.001 phase rounding, so rounding can decide `near05`.  
**Fix:** keep an unrounded phase for verdict logic or apply the tolerance before rounding.

## Nits

**10. Documentation is stale** — lines 59–61 describe the v2.4 verdict formula and do not mention the new exceptions. Update the verdict summary.

**11. Small-sample p-value approximation** — lines 577–579. Even with the fixed lag pairing, `norm.sf(rho*sqrt(nn-1))` is crude for ~10–20 transits; a permutation p-value on shuffled shifts would be safer and naturally handles ties/quantized grid values.

**12. Test gaps:** add tests for (a) quarter-dependent detrending/systematics driving coherence, (b) NaNs/gaps in `sh`, (c) 8–11-transit TTV cases, (d) overflow/short-duration/long-period `occ_max_frac`, (e) `--kbonus` + occultation, (f) an EB secondary at 5–9 % near phase 0.5, and (g) lookup of an off-phase noise dip deeper than a real phase-0.5 occultation. `--legacy-rows` behavior itself is preserved: missing new columns yield `NaN`, so the old secondary and inconsistent-depth branches still fail.
