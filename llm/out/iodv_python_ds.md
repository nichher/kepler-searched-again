## Findings

1. **`combine.py:13-17` (with `v2.py:76-77`) — barycentric correction returned without adding the measured velocity.** CONFIRMED, subject to the standard `barycorrpy` convention.  
   `get_BC_vel(...)[0]` is the correction to be added to the measured RV, not the barycentric RV. The measured redshift `z` is only passed as `zmeas`; its velocity is never added to the returned number. `v2.score` then compares this correction directly with `o.truth`.  
   Concrete case: HD 75732 has published RV ≈ 27 km/s; at a JD where the barycentric correction is ≈ −20 km/s, `bc - truth` is ≈ −47 km/s. Even after the mean removal at `v2.py:77`, the annual change of the barycentric correction gives tens of km/s rms, not 4 m/s.  
   If the installed `barycorrpy` version returns the corrected RV rather than the correction, this finding is void; the test in the last section distinguishes the two.

2. **`combine.py:13` — template velocity is composed non-relativistically.** CONFIRMED.  
   `z = D(vel) * (1 + voff/CL) - 1` uses a linear factor for `voff` while `vel` uses the relativistic Doppler factor. The correct composition of two Doppler factors is `D(vel) * D(voff)`.  
   Concrete case: `voff = 30 km/s` gives an error in `z` of `(voff/c)^2/2 ≈ 5×10^-9`, i.e. ≈ 1.5 m/s in velocity; `voff = 300 km/s` gives ≈ 150 m/s. For the listed stars the error is ≈ 1 m/s and is constant, so `v2.py:77` removes it by subtracting the mean; it is still a bias in the absolute velocity.

3. **`v2.py:170-173` and `v2.py:188-193` — approximate leave-one-night-out leaks a night back into its own template.** CONFIRMED leak; magnitude not fully estimated.  
   At iteration `k > 1`, residuals are computed with `T` equal to the full template, which already contains night `i` with weight ≈ `1/N`. Those residuals of all *other* nights are then stacked with `S.solve({i})` and added to the LOO template for night `i`. Thus night `i` reaches its own final template through the other nights. A real velocity change in night `i` can be partially absorbed; a crude upper estimate is `Δv/N` (e.g. 10 m/s over 50 nights → 0.2 m/s), but because the residual is approximately orthogonal to `dModel/dv`, the actual bias may be much smaller.  
   Additionally, `v2.py:53,61-66,152,168` always starts from `H.template(star)`. If that base template was built from all nights, every “LOO” fit still contains night `i` in the base template. This is SUSPECTED from the supplied files because `H.template` is not shown; if true, it is a larger leak than the iteration leak.

4. **`combine.py:24-48` — the supplied per-chunk errors `E` are never used.** CONFIRMED.  
   `chunk_series(V, E, ...)` accepts `E` but the body uses only `V`; `v2.py:75` and `v2.py:217` pass `None`. Weights come only from the empirical scatter `s` estimated from the same nights.  
   Concrete case: over only 5–10 nights, a noisy chunk with true photon error 50 m/s can by chance have robust scatter near the 4 m/s floor and receive weight `1/16`, while a genuinely 25 m/s chunk gets `1/625`. The first chunk can dominate the night velocity and the quoted error is not the photon-noise error. This is a statistical error in both weights and quoted errors; velocity error not estimated.

5. **`extract2.py:109` — masked pixels replaced by the model contribute flux but zero variance.** CONFIRMED.  
   `err` includes a pixel only when `np.isfinite(V)`. For a masked pixel with `V = inf`, `bad` is true and `Dr = M` is included in `f` at line 105, but line 109 gives it zero variance.  
   Concrete case: if a bad column or saturated region covers 10% of the aperture and is replaced by `M`, the extracted flux is still updated by the model, while the formal sigma ignores the uncertainty of that replacement. `sigma` is therefore underestimated; velocity error not estimated.

6. **`extract2.py:33-36` and `extract2.py:126` — pixel-flat noise is computed but not propagated.** CONFIRMED.  
   `pixel_flat` returns `1/sqrt(sm)` as the expected flat noise, but `extract_frame` only does `var = var / pflat**2` and ignores the returned flat error. The residual pixel-to-pixel flat pattern is static in detector coordinates and can imprint a spurious RV as stellar lines move across it.  
   Concrete case: a 1% flat error pattern moves across a stellar line as the barycentric velocity changes by several pixels; the induced RV is not included in `sigma` and is not estimated here. Marked CONFIRMED for the missing propagation; velocity error not estimated.

7. **`v2.py:77` — constant barycentric/relativistic offsets are hidden by mean subtraction.** CONFIRMED.  
   `d = bc - tr; d = d - np.nanmean(d)` removes any constant offset, including the `≈1.5 m/s` error from finding 2 and any constant template/zero-point error. This is not an additional velocity error, but it means the quoted “accuracy” cannot detect absolute barycentric or relativistic biases.

## Three findings I would fix first

1. **Missing measured velocity in `combine.bary` (`combine.py:13-17`).**  
   Test: on one night with a known topocentric RV, print `get_BC_vel(...)[0]` and compare both `combine.bary(...)` and `vel_total + get_BC_vel(...)[0]` against the barycentric RV convention of your installed `barycorrpy`; the two differ by the stellar RV (tens of km/s), not by m/s.

2. **Template leakage in the LOO chain (`v2.py:170-173,188-193` plus `H.template`).**  
   Test: inject a 10 m/s offset into a single night with `v2.inject_obs`, run `chain_obs` with the current approximate LOO and with an exact LOO that refits every night after removing night `i` from every stack; compare the recovered velocity of the injected night. A leak shows up as recovered amplitude < 10 m/s and as a difference between the two chains.

3. **Chunk weighting/errors ignoring `E` (`combine.py:24-48`).**  
   Test: generate synthetic `V` with known per-chunk photon errors varying by a factor 10 and known night velocities; run `chunk_series(V, E)` and check whether the recovered night velocities and quoted errors match the inverse-variance weighted solution. Currently `E` has no effect, so the test will show misweighting and wrong error bars.
