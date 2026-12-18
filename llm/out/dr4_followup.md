**orbit_window_single.py**

- **Line 38 — misses conjunctions.** `range(n0, n0 + 6)` searches only 6 cycles. For e.g. P=100 d and a 1520-d window, ~15 cycles are needed; conjunctions after cycle 6 are silently missed. Fix: compute both bounds from the window, e.g. `n1 = math.floor((t_hi - t0)/P) + 1; for n in range(n0, n1 + 1):`.

- **Lines 36, 41–42 — period-error propagation undercounts.** `n * period_error` uses cycles relative to `t0 = t_peri + M/(2π)P`, not cycles from periastron. The correct total is `(n + M/(2π)) * period_error`; for n=0 and phase ~0.5, half a period of error is omitted. Also quadrant wrapping can shift `t0` by ±P, changing `n`. Fix: propagate using the total cycle count from periastron, e.g. `m = n + phase; sig = sqrt(sig_tperi**2 + (m*period_error)**2 + ...)`.

- **Line 51 — duration formula wrong.** The `asin` argument omits the planet radius: for a 1 R_Jup body the chord is `Rstar + Rp`, so use `(rs + 0.10045)*0.00465/a_au`. The eccentricity factor is also wrong: it multiplies by `sqrt(1-e^2)` but omits the conjunction denominator `(1 + e sinω)`. Fix: `... * sqrt(1-e**2)/(1 + e*sin(omega_conj))` (or evaluate both ambiguous conjunctions). This can be a tens-of-percent error for significant e.

- **Line 89 — duplicate-dip suppression too small.** Fixed 1-day separation is shorter than a 48-h (2-d) box, so multiple grid points inside the same long dip can all be “picked”. Fix: require separation larger than the relevant dip half-width, e.g. `> max(dh, p[2])/24/2` or a multiple of duration.

- **Line 67 — crash on empty light curve.** If all quarter files are skipped by the `<200` check, `t` is an empty list and `np.concatenate(t)` raises `ValueError`. Fix: return early / raise a controlled error if `not t` before concatenating.

**label_overrides.py**

- **Lines 23–31 — KOI-name matching is effectively broken.** `_match` returns `False` as soon as KIC is missing or differs, before checking `koi`. Thus a KOI override cannot match a row whose KIC differs or is absent, contrary to “KIC+period or KOI name”. Fix: check the KOI-name match first and independently; only require KIC for the KIC+period branch.

- **Line 20 — KOI-only override rows are dropped.** `load()` keeps only rows with non-empty `kic`, so an override identified solely by KOI name never loads. Fix: keep rows with non-empty `kic` **or** non-empty `koi` (and validate match fields in `_match`).

Input mutation: `apply()` copies each row and returns a new list; that part is correct.
