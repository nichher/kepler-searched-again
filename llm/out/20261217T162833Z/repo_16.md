- **HIGH | sure** — `tools/analysis/vet_periodic.py:129-131`  
  `src = np.flatnonzero(qt == dest_quarter(q))`  
  `if src.size == 0:`  
  `    continue`  
  In `VET_TRANSFORM=scramble`, if a same-season source quarter is absent (e.g. missing Q5 when filling Q1), the whole destination quarter is dropped instead of keeping its timestamps and padding the copied columns with bad-quality/NaN values as the docstring says. This silently removes cadences from a false-alarm vet.  
  **Fix:** remove the `continue`; for `t`/`qt` append the slot, and for other columns pad all `n` entries with quality `1` or `NaN`.

- **MED | sure** — `tools/analysis/vet_periodic.py:344` and `:598`  
  `out['offset_converged'] = bool(res_o.success)`  
  …  
  `if sky.get('offset_indeterminate') or 'offset' not in sky or not sky.get('offset_converged', True):`  
  The comment at 342-343 says a finite Nelder-Mead optimum at the iteration limit is kept if the Hessian is positive definite, but `offset_converged` is set from `res_o.success`; `vet()` then rejects every non-`success` result anyway. A valid finite, PD-Hessian offset from a maxiter stop is marked indeterminate and verdict falls back to the pooled detector rule, which can change a centroid fail/pass. Null offset samples are also excluded at line 569.  
  **Fix:** after the Hessian checks, set `out['offset_converged'] = True` (keep `res_o.success` as diagnostic), or remove the convergence rejection in `vet()`.

- **MED | sure** — `tools/analysis/vet_periodic.py:642-650`  
  `dall, _ = wm(sub)`  
  …  
  `ds, es = wm(sub & (q_ >= 0) & (q_ % 4 == sn))`  
  …  
  `smf = min(sd) / dall`  
  Transits spanning two quarters get `q_ == -1`, so they are excluded from the season groups but still included in `dall`. The season chi-square then compares season depths to a weighted mean polluted by the excluded transits, and `season_minfrac` uses the same polluted denominator. This can trigger or hide the `seasonal` verdict.  
  **Fix:** for the season test compute `dall_s, _ = wm(sub & (q_ >= 0))` and use `dall_s` in both the chi-square and `smf`.

- **MED | likely** — `tools/analysis/vet_periodic_v22.py:288`  
  `qtr = qt[np.searchsorted(t, tc).clip(0, len(t) - 1)]`  
  A transit near a quarter edge whose centre falls in a gap after that quarter’s last cadence is assigned to the next quarter’s `qt`, corrupting `season_p` / `season_minfrac`. For a two-quarter transit it arbitrarily assigns one quarter.  
  **Fix:** take the quarter(s) from the actual in-transit cadences and exclude mixed-quarter transits, as done in v2.4.

- **LOW | sure** — `tools/analysis/vet_periodic.py:270,309,334,602`  
  `sd = np.array([rx[it].mean(), ry[it].mean()]); dq = float(-res[it].mean())`  
  …  
  `r = ss - dq * o`  
  …  
  `out['cen_offset_ra_arcsec'] = round(float(off[0]), 3)`  
  For a dimming source at sky offset `r`, the in-transit centroid shift is `s ≈ -d*r`; fitting `s = d*o` makes `o` opposite the true source direction. Magnitudes/verdicts are unaffected, but `cen_offset_ra_arcsec` / `cen_offset_dec_arcsec` point the wrong way on the sky.  
  **Fix:** fit `s = -d*o` or negate `off` before writing the RA/Dec offsets.

- **LOW | sure** — `tools/analysis/vet_periodic_v22.py:69`  
  `cols['crowd'].append(np.full(len(d), float(h[1].header.get('CROWDSAP', np.nan) or np.nan)))`  
  A valid numeric `CROWDSAP = 0.0` is falsy and becomes `NaN`. This corrupts the reported `crowdsap`; v2.2 does not use it in `verdict()`.  
  **Fix:** handle `None`/empty strings explicitly as in v2.4 instead of using `or np.nan`.
