**1. Correctness bugs**
- **High** — `HARD` omits the standard Argabrightening bit 16 (and bit 64 aperture cosmic ray); the docstring assigns Argabrightening to 2048 (`weird_features.py:8-10,52`). Argabrightening cadences are therefore retained. The single-outlier filter may catch some bit-64 events, but not extended ones.
- **Medium** — Empty phase bins are stored as profile value 0 and `bowley(prof)` is computed on all bins including those zeros (`weird_features.py:137-148`). `fold_skew` is biased whenever up to 20% empty bins are allowed.
- **Medium** — `events()` counts a single non-above-threshold cadence inside a run toward `minlen` (`weird_features.py:161-163`), so two real dip cadences plus one noisy gap cadence can qualify as a 3-cadence event.
- **Low/Medium** — Merge uses event centers and a shifting averaged center; adjacent events can fail to merge or merge transitively (`weird_features.py:169-176`). It also sums durations across gaps.
- **Low** — When no periodic model is found, `per_p=0.0` is written (`weird_features.py:145-148,274`), so downstream `10**per_p` is shown as 1.0 d (`weird_score.py:149`, `weird_plot.py:67`).
- **Low** — `slow_sap` compares PDC after gap/outlier cleaning against raw SAP with only hard flags (`weird_features.py:187-214`); gaps/outliers inflate SAP range and bias the ratio.
- **Low** — No guard against zero `s`/non-finite features before scoring (`weird_features.py:270`, `weird_score.py:55-66`); an `inf` feature can break `IsolationForest`.
- Dip/brightening signs and arrays after masking are otherwise aligned correctly.

**2. Event finder / merge**
- **High** — `rr = res - running_median(t,res,3.0)` (`weird_features.py:277-278`) removes multi-day dips/brightenings: a 2–3 day dip is largely fitted by the running median. Days-long Boyajian-like events are missed or only edges survive.
- **High/Medium** — `events()` requires every cadence except isolated single gaps to stay above threshold (`weird_features.py:151-168`). A noisy or multi-component long dip splits into pieces; the 0.5 d center merge cannot reassemble events separated by days. So long dips are both missed by the median filter and split by the finder.
- **Medium** — `sr=max(noise(rr), MAD(rr))` is defensible for suppressing ordinary scatter, but real residual variability/outliers inflate the MAD, raising the threshold and hiding weaker events. It is not robust to a star with many real events.
- **Low** — `near_gap()` only considers a ±0.15 d window around the event center (`weird_features.py:180-184`), not the event edges; long events can look nongapped.

**3. Periodic model**
- **High/Medium** — Folding at the 3 strongest binned Lomb-Scargle peaks, twice each, and subtracting a mean profile is not robust. A single aperiodic dip can align with one phase bin; subtracting that mean in-sample lowers the residual and lets a spurious period be selected (`weird_features.py:125-148`). Use median/robust bins or fit/mask out events; evaluate on held-out cadences.
- **Medium** — In-sample variance reduction with 100–200 bins is optimistically biased; sparse phase coverage and the allowed 20% empty bins worsen it. It can absorb broad aperiodic structure.
- **Medium** — `mult=2` with min frequency `1/40` allows periods to 80 d, outside the stated 40 d range; near Nyquist, 100/200-bin folds are meaningless (`weird_features.py:126-134`).
- **Low** — `dw`/frequency sampling uses `1/(4*baseline)` and up to 24 d⁻¹, producing ~100k frequencies per star; this is both costly and unnecessary for this pilot (`weird_features.py:125-127`).

**4. Shared-moment test**
- **High/Medium** — Background `wide` counts events, not unique stars (`weird_score.py:98-99`), while `near` counts unique stars (`weird_score.py:96-97`); multiple events from one other star inflate λ.
- **Medium/High** — The ±15 d background window includes the ±0.25 d signal window (`weird_score.py:96-100`); a spacecraft cluster raises its own local rate and can make itself less significant. Estimate background excluding the candidate window.
- **Medium** — The denominator is fixed at 30 d even at mission edges/quarter gaps (`weird_score.py:98-100`); truncated/gappy intervals get underestimated λ and more false flags. The `0.05` floor is arbitrary.
- Excluding the star itself is done correctly in both `near` and `wide`; `poisson.sf(near-1,lam)` is the correct tail probability.
- Counting every star once in `near` is correct; counting each star once in `wide` is not.

**5. SAP-vs-PDC check**
- **Medium** — The direction is right: SAP/PDC depth near 0 flags PDC-only structure (`weird_features.py:220-241`, `weird_score.py:129-133`). But the ±0.6–2 d side fit includes event shoulders for events longer than ~0.6 d, `r.max()` is not tied to the event duration, and no significance/noise check is made.
- **Medium** — SAP has a larger aperture and more contamination; a real event diluted in SAP can give ratio <0.3 and be falsely labelled PDC-only. Conversely SAP noise can dominate the 3-cadence maximum in a shallow event and hide a PDC artifact.
- **Low** — `slow_sap` is not the same statistic as `slow_brt` (quadratic-removed range vs 1-day max), so the `slow_brt>1 && slow_sap<0.3` combination is not a clean like-for-like check (`weird_features.py:187-217,300-315`, `weird_score.py:133`).

**6. Scoring**
- Fitting the rank transform and isolation forest on the reference sample only is done correctly (`weird_score.py:58-66`).
- **Medium/Low** — `pr()` uses `searchsorted(..., side='left') + 0.5` divided by `len(rv)` without clipping (`weird_score.py:71-73`). An answer-key value above the maximum reference value gets >100th percentile; the maximum reference star itself gets <100. Ties are under-ranked. Cap or use a midrank/(N+1) convention.
- **Low** — `Z` clips answer-key extremes at 1e-4/1-1e-4 (`weird_score.py:63`), while `pr` does not clip the resulting scores; the two conventions are inconsistent.

**7. Full-run scalability**
- **High** — `events()` is a Python while loop over ~65k cadences, twice per star (`weird_features.py:151-177`); `running_median()` loops over thousands of 0.25 d bins in Python (`weird_features.py:95-114`). At 200k stars this is far too slow.
- **High** — Lomb-Scargle over ~100k frequencies plus full `argsort` and six 100/200-bin folds per star (`weird_features.py:125-148`) is prohibitive at 200k stars.
- **High** — Shared-moment test: with up to 10 stored events per star, ~2M events; for each event it sums over all events in ±15 d (`weird_score.py:98-99`), which can be tens of thousands of entries per event. This will be catastrophically slow. Precompute counts by time bins/unique stars.
- **High** — Fetching 200k Kepler stars means millions of FITS downloads/listings and roughly hundreds of GB of NPZ cache (`weird_fetch.py:34-70`); per-star `savez_compressed` is also CPU-heavy.
- **Medium** — Features are accumulated as a list of all row dictionaries before writing (`weird_features.py:365-379`), wasting GBs at 200k stars.
- **Medium** — `IsolationForest(n_estimators=1000)` is single-threaded (`weird_score.py:66`); set `n_jobs`.
