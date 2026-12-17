**MED – residual/keep mask inconsistent in detrending**
`tools/analysis/glow_search.py:159-164`
```python
for _ in range(2):
    c, *_ = np.linalg.lstsq(V[k], y[i][k], rcond=None)
    r = y[i] - V @ c
    ...
    k = np.abs(r) < clip * s_ ...
res[i] = r; keep[i] = k
```
The returned `keep` is updated after the last fit, but `res` is from the fit using the *previous* mask. A point can therefore be returned as kept while being excluded from the polynomial fit, or vice versa. Downstream `analyse` then filters `t,r,q,y,seg` by this mismatched `k`. Fix: either return the mask used in the final fit, or refit once more with the final `k` before returning `res`.

**MED – `survives` removes genuine integer-ratio independent signals contrary to its contract**
`tools/analysis/glow_search.py:242-247`
```python
c, _, _ = harmonic_fit(t, y, dy, 1.0 / f_rep, (1, 2, 3))
res = y - harmonic_model(t, c, 1.0 / f_rep, 3)
dc = harmonic_fit(t, res, dy, 1.0 / f_m, (1, 2))[2]
```
If a real independent signal sits at exactly `2*f_rep` or `3*f_rep`, the representative’s 3-harmonic fit absorbs and subtracts it, so `dc` at `f_m` collapses to noise and `survives` returns false. The family merge then drops the second signal, despite the docstring saying independent signals at simple ratios such as 2:1 stay. Fix: do not merge exact integer harmonics as independently recoverable (document the limitation), or restrict the `survives` test to non-integer ratios.

**MED – one empty null window poisons all null-summary statistics**
`tools/analysis/gp_depth.py:711-738` and `562-567`
```python
depth, err, _ = _profile(windows, np.asarray(theta, dtype=float))
...
"mean_ppm": float(np.mean(null_depths)),
"std_ppm": float(np.std(null_depths, ddof=1)),
```
For a long-period/single-transit star, or a shift landing in a data gap, `extract_windows` can return `[]`; `_profile` then returns `(nan, nan, -inf)`. `np.mean`/`std`/`median` over the list containing one NaN make every summary statistic NaN, while `n_ge_real` silently treats NaNs as false. Fix: filter `finite = null_depths[np.isfinite(null_depths)]` and report `n_valid`; compute summaries on `finite`.

**LOW/MED – PDCSAP normalization median includes rejected quality cadences**
`tools/analysis/gp_depth.py:324-331`
```python
med = np.nanmedian(flux)
...
keep = (np.isfinite(t) & ... & (qual == 0))
Y.append((flux[keep] / med - 1.0) * 1e6)
E.append(err[keep] / abs(med) * 1e6)
```
The per-quarter multiplicative scale is computed before quality filtering. If a quarter has many finite but bad-quality cadences biased above/below the target, all retained fluxes and errors are scaled by the wrong median, directly biasing depths and errors in ppm. Fix: compute `med` after defining `keep` (or from `flux[keep]` with a guard for no valid points).

**LOW – zero rotation period crashes a whole star rather than being ignored**
`tools/analysis/glow_search.py:831-835` and `627-634`
```python
out[int(...)] = float(r.get('prot') or r.get('Prot'))
...
abs(P * mult / pr - 1) < cu['rot_tol']
```
`read_prot` accepts `0` or negative `prot`; `analyse` then divides by `pr` and raises `ZeroDivisionError` (or matches nonsensically for negative values). `run_one` catches this and returns no rows/status error for the star. Fix: reject non-finite/`<=0` periods in `read_prot` and guard `rel`/rotation matches with `pr > 0`.

**LOW – SAP gate can divide by zero when CROWDSAP is zero**
`tools/analysis/glow_vet.py:142-154`
```python
cr = crowd if np.isfinite(crowd) else 1.0
...
out['sap_frac'] = float(np.linalg.norm(dvec) / (cr * pamp)) if pamp > 0 else np.nan
```
If a quarter/header gives `CROWDSAP == 0` and the fitted PDC amplitude is nonzero, `cr * pamp == 0` and the vetting of the whole star fails. Fix: require `cr > 0 and pamp > 0`; similarly guard `blend_amp_frac` on `crowd < 1`.

**LOW – null shifts invalid for short periods**
`tools/analysis/gp_depth.py:635-636`
```python
shifts = rng.uniform(2.0, period - 2.0, size=n_null)
```
For any period `<= 4 d`, the lower bound is `>=` the upper bound, so `uniform` raises (or cannot avoid real transits). The CLI accepts such periods without validation. Fix: validate `period > 4`, or handle short periods with modulo shifts that avoid the transit window.
