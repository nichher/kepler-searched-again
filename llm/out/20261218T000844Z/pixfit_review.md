## Findings

**1. PRF handling — minor bug (line 194).** The PRF is inverse-distance-mixed at the *stamp centre* (`col0+nx/2, row0+ny/2`) and then that single spline is evaluated at offsets from each star. The docstring says "interpolated to the star's CCD position". The PRF shape is position-dependent, so each star should get its own inverse-distance mix at its own `(col0+pos[k,0], row0+pos[k,1])`. For a 0.3-px pair this is small, but it is wrong. Fix: call `load_prf` per star (or at least at the target position) and pass that spline to `prf_image`. Everything else in PRF handling (CRVAL1P=column/CRVAL2P=row, CDELT1P→cols/CDELT2P→rows, axis0=row, `RectBivariateSpline(rows, cols, prf)`, `ev(dr, dc)`, normalisation by `sum*cd1*cd2`, `all_world2pix` giving (x=col, y=row), `1CRV5P/2CRV5P` as col0/row0) is correct.

**2. Gaia epoch propagation — no bug.** `tmid = 2010 + (BKJD + 2454833 − 2455197.5)/365.25` is the correct J2010.0 decimal year; `pmra` already contains cos δ so dividing by `cos(dec)` is right; `pmdec` needs no cos.

**3. Two-pass jitter treatment — no clear bug, but note the caveat.** The median filter width is `args.hp` days. If `hp` is not ≫ P/2, the median filter will partially absorb the periodic gradient component and the pass-2 refit will bias the per-source amplitude. With the default 2 d and P/2 ≈ 0.33 d this is fine, but it is a real failure mode if `--hp` is set near P/2. Also, because the gradient terms `Mx, My` are derivatives of the *sum* of PRFs, a signal in one source that leaked into `cx, cy` in pass 1 is projected back onto *all* PRFs in pass 2 — the same inter-source leakage that exists without the two-pass treatment is not removed. Not a code bug per se.

**4. Harmonic fit / combining — minor issues.**
- Line 139: amplitude error uses only the diagonal of the covariance (`(a·ea)² + (b·eb)²`), ignoring the a–b covariance. With gaps (uneven sampling) a and b are correlated and the error is underestimated. Fix: include `2·(a/amp)·(b/amp)·cov[a,b]`.
- Lines 528–531: the combined e⁻/s error uses the *amplitude* error as the weight for both `a` and `b`, and `e = 1/√Σw` is the error of one component, not of `hypot(ca,cb)`. Fix: return `ea, eb` from `harmonic_fit` and weight `a` and `b` separately; propagate `err_e = sqrt((ca·ea_c)² + (cb·eb_c)²)/hypot(ca,cb)`.
- Concatenating high-passed series assumes phase coherence across quarters; that is a design assumption, not a bug, but if P is slightly off the concatenated amplitude is biased low.

**5. K2 transit mode — no bug.** `t0 = t0_mjd − 54832.5` is the correct MJD→BKJD conversion; `transit_depth` wraps phase correctly; `shift_mask` and the POS_CORR regression on nearby unmasked cadences are correct; the local linear baseline in `transit_depth` is correct. The injection is placed at `t0 + 0.37P` and measured at the same phase.

**6. decorrelate() — two real bugs.**
- **Line 344:** `return f - X @ b + b[0]` subtracts only the quadratic, **not the slow trend `tr`**. `tr` was used only to form `r` for fitting the quadratic. The docstring says the slow trend is removed. Fix: `return f - tr - X @ b + b[0]` (or `return r - X @ b + b[0]`).
- **Line 339:** `ndimage.median_filter(f[out], size=w, mode='nearest')` is applied to the *non-contiguous* out-of-signal array, so the median-filter width in time is not `slow` days — it varies with how many signal windows are removed. Fix: interpolate `f` onto a uniform time grid (using `t[out], f[out]`), median-filter that, then interpolate back to `t`.
- The quadratic is fitted outside the transit windows, so it cannot directly absorb the transit, but if the pointing shift changes across a transit (roll reset) the extrapolated quadratic can still subtract part of the transit. That is a design limitation, not a code bug.

**7. Injection test — no bug.** In harmonic mode `frac = m[0][0]['a'] / amp` is the in-phase cosine component of the injected `amp·cos(2πt/Pi)` at `Pi`, which is the correct leakage element. In transit mode the depth difference divided by `amp` is correct. The `--inj-err` offset toward the nearest other source is applied correctly.
