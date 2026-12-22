**Short answer.** No: the sealed run is not a clean hold-out. It is a same-star, same-season, same-template-pool test. The paired same-night scatter is fair in one narrow sense, but the statistic removes each star’s mean, so it cannot detect absolute RV zero-point errors. The 40× speed claim is only for the fit, not end-to-end. There are numeric/protocol disagreements between README and freeze. Serious findings below.

## Findings

1. **Sealed nights are not independent of tuning/other sealed nights via templates and chunk calibration — CONFIRMED for construction; SUSPECTED for bias magnitude.**  
   Citations: `README.md:25-26`, `README.md:100`, `v2_freeze.md:15-19`, `sealed.py:12-15`.  
   The freeze says all nights of the star, tuning and sealed, are used in the template chain, with leave-one-night-out for the target night only (`v2_freeze.md:15-17`), and that chunk offsets/weights come from the chunk series of all nights (`v2_freeze.md:18-19`). `sealed.py:13` runs `chain_obs` on all nights and `sealed.py:15` calls `combine.chunk_series(V[ok], None)`. The admission that the intermediate full template has seen the target night at weight 1/N (`v2_freeze.md:16-17`) is a leak. Because tuning/sealed are interleaved by date, a sealed night’s template also includes immediately neighbouring tuning nights and other sealed nights. Case: for any sealed night S, the final template excludes S but includes S’s adjacent tuning night; the intermediate stack includes S at 1/N. A night-to-night line-profile change or instrumental drift contaminates the template. Velocity error: **not estimated** from these files.

2. **The freeze itself admits sealed-night information was used to set the method — CONFIRMED.**  
   Citations: `v2_freeze.md:4-6`, `v2_freeze.md:11-12`.  
   Lines 5-6 say one sealed night was used to validate extraction by residual/chunk scatter and that extraction log lines of sealed nights were read; line 6 says the frame rule was derived from those log lines and one raw-frame look. Case: a sealed frame with worst order-match correlation 0.79 versus 0.81 is included or rejected by a threshold chosen after inspecting sealed log lines. This is not a fully sealed method. Velocity error: **not estimated**.

3. **Same four stars throughout; no unseen-star validation — CONFIRMED.**  
   Citation: `README.md:100`; also `README.md:10`.  
   The README itself says development used the same four stars and no unseen star has been scored. Case: a fifth star with different line broadening, barycentric range, or detector saturation is outside the validated sample. This is not a numerical independence bug for the four stars, but it limits the claim “tested on four bright stars” as a general validation. Velocity error: **not estimated**.

4. **The v1 comparison is explicitly not a clean sealed baseline — CONFIRMED from README; SUSPECTED for the exact gate2 rows.**  
   Citations: `README.md:27-28`, `v2_freeze.md:54-56`, `sealed.py:17`.  
   README says v1 numbers were made with all nights; the freeze says the comparison v1 numbers come from `out/gate2_*.txt` and are leave-one-night-out. Those statements do not obviously describe the same baseline. `sealed.py:17` loads `gate2_{st}.txt` and indexes it by `idx`. If any gate2 file has a different night list/order, v1 and v2 residuals are mispaired. Velocity error: **not estimated**.

5. **Mean-removed scatter cannot measure absolute accuracy — CONFIRMED.**  
   Citations: `sealed.py:3-4`, `sealed.py:18-20`, `README.md:20-23`.  
   `sealed.py:20` calls `rms(d, sealed & both)`, and `rms` at line 19 subtracts `np.mean(x[m])`. So every star’s mean residual is removed before RMS. Case: add a constant +1000 m/s to every iodine-c velocity for every star; the reported 4.0 m/s pooled scatter is unchanged. Thus the table can hide an arbitrary zero-point error. The README heading “Accuracy” overclaims. Velocity error: **1000 m/s example is completely invisible**.

6. **Scatter uses population standard deviation, not sample standard deviation — CONFIRMED.**  
   Citation: `sealed.py:19` uses `np.std(x[m])` with default `ddof=0`.  
   Case: HD 9407 has 5 sealed nights and reported 2.4 m/s in `README.md:35`; with `ddof=1` it becomes \(2.4\sqrt{5/4}=2.68\) m/s, a 0.28 m/s change. This slightly understates scatter, worst for the 5-night star. Velocity error: **0.28 m/s for the cited case**.

7. **The sealed scorer calls `chunk_series` differently from the harness tuning scorer — SUSPECTED method mismatch.**  
   Citations: `sealed.py:15` passes `None` as the second argument; `harness.py:52-53` passes `E = np.array([r['verr'] for r in R])`; `v2_freeze.md:18` says “with defaults”.  
   If `E` is used as per-night/chunk weighting, tuning and sealed scoring are not the same estimator. Case: one night with half its chunks high-error is downweighted in `harness.finish` but equally weighted in `sealed.py`. Velocity error: **not estimated**.

8. **v1 row alignment is assumed, not checked — SUSPECTED.**  
   Citation: `sealed.py:17` indexes `(g1[:,1]-g1[:,3])[idx]` with no night-ID check; `sealed.py:20` only checks finite values.  
   Case: if one gate2 row is missing before a sealed night, all later `d1` values are shifted by one night; `both` cannot detect it. The v1 RMS would be wrong by an amount depending on the night-to-night velocity spread. Velocity error: **not estimated**.

9. **Speed claim is fit-only, not end-to-end — CONFIRMED overclaim.**  
   Citations: `README.md:10`, `README.md:65-74`.  
   The table compares one CPU core and same spectra for the fitting step (`README.md:65`), and explicitly excludes the new extraction, which takes 15-25 s per raw frame (`README.md:73-74`). The ratio 81-93 over 2.0-2.3 is indeed about 35-47×, so “about 40×” is defensible for the fit only. Case: a star-night with four raw frames has 60-100 s extraction plus ~2 s fit; the unqualified sentence at `README.md:10` no longer means 40× end-to-end. Velocity error: not applicable / **not estimated**.

10. **README tuning numbers disagree with the frozen tuning table — CONFIRMED.**  
    Citations: `README.md:32-35` versus `v2_freeze.md:27`; night count `README.md:33` versus `v2_freeze.md:39` and `README.md:50`.  
    Examples: HD 10700 tuning v2 is 3.6 in README but 3.18 in the freeze; HD 9407 is 2.4 versus 2.11; HD 10700 tuning count is 10 in the README table but 12 in the injection line. Case: HD 10700 differs by 0.42 m/s in scatter and by two nights. It may be a different mask, but the README does not say so. Velocity error: **0.42 m/s discrepancy in tuning scatter**.

11. **Quick start omits barycentric correction — CONFIRMED and serious for a new user.**  
    Citations: `README.md:124-130` versus `harness.py:52-54`.  
    The quick start combines `r['vel'] - r['dv']` and returns `rv, err` directly (`README.md:130`). The working scorer then does `combine.bary(jd, rv + dv, ...)` (`harness.py:54`). Case: a night with a 30 km/s barycentric correction; the quick-start output is off by roughly that amount. Velocity error: **up to about 30,000 m/s**. This is the most important missing piece for a new user: a runnable end-to-end example from raw frames through template creation, barycentric correction, combination, and scoring.

## What is fair and what is not

The paired same-night comparison is fair in the narrow sense: `sealed.py:20` uses the same `both = np.isfinite(d) & np.isfinite(d1)` mask for v2 and v1, and removes each star’s mean from each baseline. Published values are used for scoring/diagnostics, not for fitting the velocity chain (`v2_freeze.md:54-56`, `sealed.py:25-27`). But mean removal hides absolute offsets (finding 5), `ddof=0` slightly understates scatter (finding 6), and the v1 row alignment is unchecked (finding 8).

## First three findings to fix

1. **All-night template/chunk leakage and sealed-log tuning** (`v2_freeze.md:4-6,15-19`; `sealed.py:13,15`).  
   Test: rerun sealed scoring twice — once with the frozen all-night chain, once with a strict hold-out where no sealed night enters any template, intermediate stack, chunk offset, or weight, and with the frame rule re-frozen without sealed logs. If the sealed RMS differs by more than the night bootstrap, the leak is material.

2. **Mean-removed scatter as the accuracy metric** (`sealed.py:19-20`; `README.md:20-23`).  
   Test: add +100 m/s to every v2 velocity and recompute the score. The current code should report the same 4.0 m/s; an absolute-RMS/mean-offset report should change immediately.

3. **Quick-start missing barycentric correction** (`README.md:124-130`; `harness.py:52-54`).  
   Test: run the quick-start snippet on a known night and compare with `harness.finish`; before fixing, the difference should equal the barycentric correction (tens of km/s). After inserting `combine.bary` and adding `dv` back, the two outputs should agree.
