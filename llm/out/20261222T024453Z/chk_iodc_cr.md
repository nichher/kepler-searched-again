# Review: iodc.c / iodc.h

## Bugs

**1. Workspace reads outside the pixel-binned array when `pad < halfwidth` — silently wrong model and Jacobian**
- Severity: high (silent, history-dependent corruption); no validation of the `pad`/`halfwidth` relationship anywhere.
- `fill_model` line 439 / `fill_jac` line 459 (`base = mar + pad*os - halfwidth*os`), consumed by `corr_many` lines 396–397, 407.
- Trigger: `osample=4, halfwidth=5, pad=4` → `base = -2`; the correlation for pixel 0 reads `Sb[-2..-1]`, i.e. the tail of `dT` (the array preceding `Sb` in the block), multiplied by `R[0..1] = L[nk-1..nk-2]`. For a multigauss with a wide component those kernel edge values are ~1e-3, so the edge-pixel model picks up ~1e-3·dT contamination that depends on the previous evaluation.
- Related fragility: with `pad ≥ halfwidth` the kernel reads still run to `nk8-1`, past the valid `Sb`/`Bq` data. This is correct *only* because `R`/`Rd` tails `[nk, nk8)` were zeroed at allocation and never written, so stale `Bq` values are multiplied by 0.0. One NaN in `Bq` (0×NaN = NaN) breaks this.
- Smallest fix: in `ws_alloc`, reject `k->pad < c->halfwidth` (return -1), and add a comment/assert that `R`, `Rd` tails must stay zero.

**2. `IODC_SINGULAR` is never returned; a singular normal matrix reports success**
- Severity: medium (API promises a status that cannot occur; callers can't detect degenerate fits).
- `iodc_fit` lines 632 and 704. A failed `cholesky` in the step loop only inflates `lam` (line 643); a failed final `cholesky` (line 704) sets `err = NaN` but the function returns `IODC_OK`.
- Trigger: `ntem = 0` (hot star) with `vary[P_TEM] = 1`. Then `T ≡ 1`, the P_TEM Jacobian column is identically 0 (line 484), `H` has a zero row/column; every trial step fails, `!accepted` → line 685 returns `IODC_OK` with the initial parameters untouched and `err = NaN`.
- Smallest fix: set a flag when the line-704 `cholesky` fails and return `IODC_SINGULAR` instead of `IODC_OK`.

**3. "No accepted step" is always reported as convergence**
- Severity: medium-low (mislabeled status, not wrong numbers).
- `iodc_fit` line 685. If every trial `fill_model` fails (easy to trigger in `compat` mode: start the fit near the atlas edge so any wavelength-parameter step moves `lam[lo..hi)` off `aw[0..n-1]` → `IODC_NOCOVER` at line 416), `f1` stays NaN for all 40 tries, `accepted = 0`, and the routine returns `IODC_OK` although the gradient may be large.
- Smallest fix: count trial failures where `fill_model` returned an error; if all tries failed that way, return `IODC_MAXIT` (or the model error) instead of `IODC_OK`.

**4. Memory leak in `ws_alloc` on spline failure**
- Severity: low (error path, but repeated calls leak steadily).
- `ws_alloc` line 290: `if (spline_build(...)) return -1;` after `w->buf` was allocated at line 264. Trigger: a chunk with `ntem` in 1..3 (`spline_build` requires n ≥ 4).
- Smallest fix: `free(w->buf); return -1;`.

**5. `cov` not invalidated on failure**
- Severity: low. `iodc_fit` lines 717–721 set `chi2`, `err`, `model` to NaN when `st >= IODC_NOCOVER` but leave `cov` as the caller's garbage. Fix: `if (cov) fill cov with NaN` in the same block.

**6. Unchecked `malloc`**
- Severity: low. `iodc_eval` line 505, `iodc_fit` line 569 — NULL deref on OOM. Fix: NULL check returning `IODC_NAN`.

**7. Monotonicity of the wavelength grid checked only at the endpoints**
- Severity: low. `fill_model` line 415 (`lam[lo] < lam[hi-1]`). A large `P_W2` with small `P_W1` can make `lam` non-monotonic in the interior; `bracket`/`spline_eval` then silently evaluate in the wrong spline interval. Fix: check `P_W1 > 0` and `|W2|` bound, or verify strict monotonicity of the grid.

## Verified correct (checked in detail)

- `expm`: argument reduction, exponent construction (`n ∈ [-1010, 0]`, `(int)n + 1023` in range), union type-punning is valid C11.
- Not-a-knot spline: end-condition substitution, Thomas solve, back-substitution, and the `c/tmean`, `ac/amean` post-scaling (spline is linear in `y`).
- Doppler chain: `D = sqrt((1+β)/(1-β))`, `dD = D/((1-β)(1+β))/c`; Jacobian columns P_VEL, P_TEM, P_IOD, P_W0/W1/W2 (lines 483–488) all match the model algebra, including the `x`, `x²` factors against `wave_grid`.
- LSF Jacobian: normalization derivative (`(dy − L·Σdy)/sy`), recentring-offset derivative `doff = (num − off·den)/sy0`, clipping factors `k0`/`k1` (hard and soft), HERMITE `d/dσ = −dfdu·u/σ` and `dHe_n/du = n·He_{n−1}`; multigauss `mg0` precomputation matches the in-loop zero-offset pass; table-kind derivative rows.
- Continuum columns (475–477) correctly *not* multiplied by `cont`; all convolved columns correctly are (line 496).
- Bound handling: the active-set pass loop (616–642) — `act/atb/fix` indexing is consistent, `fix` values are applied, previously fixed parameters are moved to the RHS correctly, lower-triangle `H` accesses at lines 626/629/666 are always row ≥ column; held-at-bound gradient test (608–609) has the right sign.
- Covariance: symmetric fill via per-column `chol_solve`, `red = χ²_data/(N_weighted − n_var)` matches the lmfit/pyodine convention; `chi2` output is data-only; the `H` used is the one at the final parameters in all three loop exits.
- `S` is zero outside `[lo,hi)` in both `fill_model` (memset, line 430) and `fill_jac` (writes only `[lo,hi)` onto that zeroed background), so `pixbin` margins are consistent between model and Jacobian.
- Fine-grid indexing at chunk edges: pixel `i` centre at fine index `(i+pad)·os + mar` is consistent with `x`, `x0`, `rebin_compat`'s `wn`, and `corr_many`'s `base + i·os` (including odd `npix`).
- `rebin_compat` interpolation guards (`j < nf−2`, `j > 0`) prevent out-of-range node access.
- `atlas_window` compat-mode window encloses `[a,b]` and never indexes `aw[n]`; non-compat `last = bracket(...)+1 ≤ n−1`.
- Allocation arithmetic in `ws_alloc` covers all pointers (17·nfp used vs 20·nf budgeted; `work` ≥ 3·max(8192, ntem)); `aligned_alloc` size is a multiple of 64; `nk8` padding and the once-zeroed tails of `R`/`Rd` are consistent between writer and reader strides (`nk` vs `nk8`).
- Thread safety: `iodc_fit_many`/`iodc_eval_many` — all mutable state is per-call stack/heap; shared inputs are read-only; `p`, `status`, outputs are disjoint per chunk. No races.
- Weight scaling of `J` in place (line 588) is safe: `J` is refilled unscaled after every accepted step before the next scaling.
- Convergence test (line 676) requires both actual and predicted reduction below `ftol·f0` twice consecutively, and only counts accepted steps — no premature-stop found beyond issue 3.

## Modelling choices inherited from pyodine that limit accuracy

- **Doppler:** the exact relativistic factor `sqrt((1+β)/(1−β))` is applied to the stellar template only (correct — the iodine cell is at rest in the telescope frame), but the shift is implemented by resampling a cubic-spline interpolation of the template, so interpolation error varies with velocity at the sub-m/s level. No convective blueshift, gravitational redshift, or in-model barycentric correction; only a single radial velocity per chunk.
- **Pixel integration:** top-hat pixel response approximated by a trapezoid over the oversampled grid (or an `osample`-point average in compat mode); assumes pixel edges fall exactly on fine-grid samples and uniform intra-pixel sensitivity. The Jacobian ignores the second-order dependence of the sub-sample wavelengths on the wavelength-solution parameters.
- **LSF sampling:** one LSF per ~2 Å chunk, sampled at `1/osample` pixel, truncated at ±`halfwidth` pixels, discrete unit-sum normalisation, and forced zero centroid (recentring) — any true LSF centroid offset is absorbed into the wavelength solution; sub-sample LSF structure aliases.
- **Continuum:** multiplicative quadratic in pixel number per chunk, with template and atlas each normalised by a mean (whole template / atlas window). This ties continuum level to the iodine-depth and template-depth parameters and makes the model discontinuous across chunk boundaries; real blaze curvature over 2 Å is only approximated.
- **Noise model:** fixed Gaussian uncorrelated pixel weights with no outlier rejection; errors are the Gaussian-Newton covariance scaled by data-only reduced χ², which is optimistic when the priors carry real information or the weights are only relative.
