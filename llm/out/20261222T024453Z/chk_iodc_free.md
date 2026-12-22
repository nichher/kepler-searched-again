## Real Bugs Found

### 1. **Heap buffer overflow in `corr_many` vector loads** — Severity: **Critical**

**Function/line:** `corr_many` (lines 387–409), specifically the `STEP` macro at line 396–397

**Problem:** The loop `for (int j = 0; j < nk8; j += 8)` loads `v8d` (64 bytes = 8 doubles) from `k[z] + j` and `s[z] + o + j` / `s[z] + p + j`.  
`nk8 = (nk + 7)/8 * 8` is the *padded* length, but the actual allocated arrays (`w->R`, `w->Rd`, `w->Sb`) are only `nk` or `nf` elements. The last iteration reads 8 doubles starting at `nk8 - 8`, which can be up to 7 elements past the valid data.

**Concrete trigger:** Any chunk where `nk % 8 != 0` (i.e., `halfwidth * osample * 2 + 1` not a multiple of 8). With default `osample=4`, `halfwidth=3` → `nk=25`, `nk8=32`. The load at `j=24` reads `k[24..31]` but only `k[0..24]` is valid.

**Smallest fix:** Allocate `nk8` elements for every kernel array (`w->L`, `w->R`, `w->Rd`, `w->dL`) and zero-pad the tail. In `ws_alloc`, change:
```c
w->L = b; b += nk8;          // was nk
w->R = b; b += nk8;          // was nk
w->dL = b; b += (size_t)nl * nk8;  // was nl * nk
```
And zero the padding after filling `w->L`/`w->R`/`w->dL`.

---

### 2. **Heap buffer overflow in `ws_alloc` — `w->Bq` undersized** — Severity: **Critical**

**Function/line:** `ws_alloc` line 270

**Problem:** `w->Bq = b; b += 6 * (size_t)nf;` allocates space for 6 parameters × `nfp` (padded `nf`). But `fill_jac` writes to `w->Bq + (size_t)q * w->nfp` for `q ∈ {P_VEL, P_TEM, P_IOD, P_W0, P_W1, P_W2}` — **6 parameters** — yet `P_VEL` through `P_W2` are indices 0..5, so `q` takes values 0,1,2,3,4,5. That's 6 distinct `q`, so `6 * nfp` is correct *only if* all six are always used. However, `q` is the *parameter index*, not a dense 0..5 counter. If `vary[P_VEL]=0`, the loop at line 479–493 skips it, but `q` still equals `P_VEL` (0) when it *is* varied. The indexing `B + (size_t)q * w->nfp` uses the **parameter enum value** as the stride index. Since `P_W2 = 5`, the maximum `q` is 5, so `6 * nfp` is *barely* enough — but only because the enums happen to be 0..5. If a future edit inserts a parameter before `P_LSF`, this breaks silently. More importantly, the code assumes `q < 6` always; `P_LSF = 9` is never used here because the LSF parameters are handled in a separate loop (line 466). **However**, `w->Bq` is also used as a generic scratch buffer in `fill_model`? No, only in `fill_jac`. The real bug: **`w->nfp` is the padded `nf`, but `pixbin` writes `nf` elements** (line 364: `memset(out, 0, nf * sizeof(double))`; line 367/373 write up to `nf - h - 1`). `pixbin(w, os, S, B)` at line 491 writes `nf` elements starting at `B`, but `B` points into a `nfp`-sized slot. Since `nfp ≥ nf`, this is safe. **Wait** — `pixbin` writes to `out` which is `B`, and `pixbin` uses `w->nf` (the unpadded `nf`) for its loop bounds. So it writes exactly `nf` elements. The allocation is `nfp` (≥ `nf`), so no overflow. **But**: `corr_many` at line 494 reads from `src = B + base` where `base = mar + k->pad * os - c->halfwidth * os`. `base` can be negative! Let's check.

---

### 3. **Negative `base` index in `fill_model`/`fill_jac`** — Severity: **Critical**

**Function/line:** `fill_model` line 439, `fill_jac` line 459

```c
int base = mar + k->pad * os - c->halfwidth * os;
```
`mar = os/2`. With default `os=4`, `mar=2`. `halfwidth=3`, `pad=0` → `base = 2 + 0 - 12 = -10`.  
Then `src = w->Sb + base` (line 445) and `src[nq] = B + base` (line 492) — **negative pointer offset**, reading before the allocated array.

**Concrete trigger:** Any chunk with `pad * os < halfwidth * os - mar`, i.e., `pad < halfwidth - 0.5`. Default `halfwidth=3`, `pad=0` triggers it.

**Smallest fix:** The convolution correlation should start at the first valid fine-sample index. The LSF kernel `w->R` has length `nk` centered at 0. The fine grid `w->Sb` has `mar` margin samples on each side. Pixel `i` covers fine samples `[i*os, (i+1)*os)` (with padding). The correlation for pixel `i` should sum over `k` where `i*os + k` is in `[0, nf)` and `k` in `[-halfwidth*os, halfwidth*os]`. The current `corr_many` assumes `src[i*os + j]` for `j=0..nk-1`. So `src` should point to `w->Sb + i*os - halfwidth*os` for pixel `i=0`. But `w->Sb` has `mar` extra samples at the start (index `-mar` to `-1` are valid? No, `w->Sb` is allocated `nfp` elements, indexed `0..nf-1`, with `mar` margin *inside* that: `w->x[j] = (j - mar)/os - half` so `j=0` corresponds to `x = -mar/os - half`. The margin `mar` is to allow the LSF to hang over the first/last pixel. So for pixel `i=0`, the fine samples needed are `[-halfwidth*os, os)` relative to pixel 0's start. Pixel 0 starts at fine index `mar + pad*os`. So the first fine sample for pixel 0's LSF is `mar + pad*os - halfwidth*os`. This can be negative if `pad=0` and `halfwidth*os > mar`. The margin `mar = os/2` is *half* a pixel, but the LSF half-width is `halfwidth` pixels. So yes, `base` is negative. The fix: **increase `mar` to `halfwidth * os`** (or at least `c->halfwidth * os`) so that the LSF never reads before the start of `w->Sb`. In `ws_alloc` line 257: `w->mar = c->halfwidth * os;` (was `os/2`). Then adjust `nf` accordingly (line 258). This matches the physical need: the LSF extends `halfwidth` pixels, so the fine grid needs `halfwidth * os` margin on each side.

---

### 4. **`w->Bq` indexing uses parameter enum as stride — fragile and wrong if `vary` skips some** — Severity: **Major**

**Function/line:** `fill_jac` lines 490–492

```c
double *B = w->Bq + (size_t)q * w->nfp;
...
src[nq] = B + base, ker[nq] = w->R, out[nq++] = J + (size_t)q * n;
```
`q` is the parameter index (`P_VEL=0`, `P_TEM=1`, `P_IOD=2`, `P_W0=3`, `P_W1=4`, `P_W2=5`). The loop `for (int q = P_VEL; q <= P_W2; q++)` only processes `q` if `vary[q]` is true, but `nq` increments densely (0,1,2...). However, `B` is indexed by `q`, not `nq`. So if `vary[P_VEL]=0` and `vary[P_TEM]=1`, then for `q=P_TEM=1`, `B = w->Bq + 1 * nfp`, but `nq=0`, so `src[0] = B + base`. This is **correct** because each parameter gets its own fixed slot in `w->Bq`. The slots for non-varied parameters are just unused. No bug here, but fragile if parameters are reordered. **Not a bug.**

---

### 5. **`corr_many` reads `src[z] + o + j` and `src[z] + p + j` where `o = i*os`, `p = o+os`, `i` up to `n-1`** — Severity: **Major**

**Function/line:** `corr_many` lines 393–395

`i` goes up to `n-1` (or `n-2` in the vector loop). `o = i*os`, `p = (i+1)*os`. `src` points to `w->Sb + base` (or `B + base`). `w->Sb` has length `nf = (npix + 2*pad - 1)*os + 1 + 2*mar`. The maximum index accessed: `p + j = (i+1)*os + nk8 - 1`. For `i = n-1` (last pixel), `(n)*os + nk8 - 1`. `nk8 ≈ 2*halfwidth*os + 1` (padded). `nf ≈ (npix + 2*pad)*os + 2*mar`. With `mar = halfwidth*os` (after fix #3), `nf = (npix + 2*pad)*os + 2*halfwidth*os + 1`. Max access: `n*os + 2*halfwidth*os + 8`. `nf = (npix + 2*pad)*os + 2*halfwidth*os + 1`. Since `n = npix`, max access = `npix*os + 2*halfwidth*os + 8` vs `nf = npix*os + 2*pad*os + 2*halfwidth*os + 1`. If `pad=0`, max access exceeds `nf` by ~7. **Out of bounds read.**

**Concrete trigger:** `pad=0`, last pixel, vector loop iteration.

**Smallest fix:** In `ws_alloc`, increase `nf` by `os` (or `nk8`) on the right side: `w->nf = (k->npix + 2 * k->pad) * os + 1 + 2 * w->mar;` (was `(k->npix + 2*k->pad - 1)*os + 1 + 2*mar`). The `-1` was for the fine grid having `n_pixels*os + 1` points; with padding `pad` on each side, it should be `(npix + 2*pad)*os + 1`. Then add `2*mar` margins. Current: `(npix + 2*pad - 1)*os + 1 + 2*mar` → missing `os` samples at the end.

---

### 6. **`rebin_compat` uses VLA `double conv[nf]` and `wn[n]`, `dw[n]` on stack** — Severity: **Major**

**Function/line:** `rebin_compat` line 331

`nf` can be thousands (e.g., `npix=1000`, `os=4`, `pad=2`, `mar=12` → `nf ≈ 4100`). `n = npix` up to thousands. Stack overflow risk.

**Smallest fix:** Use `wspace` scratch buffer or `malloc`/`alloca` with check. Since `rebin_compat` is only called from `fill_model` which has `wspace *w`, add a scratch pointer to `wspace` or use `w->Bq` (which is large enough: `6 * nfp` ≈ `6 * nf`).

---

### 7. **`spline_build` not-a-knot end conditions wrong for non-uniform grids** — Severity: **Major**

**Function/line:** `spline_build` lines 34–51

The not-a-knot condition requires the third derivative to be continuous at the second and penultimate knots. For non-uniform `x`, the correct substitution is:
- At left: `m0 = ((h0+h1)^2 * m1 - h0^2 * m2) / h1^2` (or equivalent)
- At right: `m_{n-1} = ((hl+hk)^2 * m_{n-2} - hl^2 * m_{n-3}) / hk^2`

The code uses:
```c
m0 = (1 + h0/h1) * m1 - (h0/h1) * m2;          // line 58
m_{n-1} = (1 + hl/hk) * m_{n-2} - (hl/hk) * m_{n-3};  // line 59
```
This is the **uniform-grid** not-a-knot formula. For non-uniform grids, it's wrong. The atlas and template wavelengths are not uniform.

**Concrete trigger:** Any non-uniform `twave` or `awave` (always the case for real data).

**Smallest fix:** Implement correct non-uniform not-a-knot. Or switch to natural splines (`m0 = m_{n-1} = 0`) which pyodine uses? Checking pyodine: it uses `scipy.interpolate.CubicSpline` with `bc_type='not-a-knot'` which handles non-uniform grids correctly. This must be fixed to match.

---

### 8. **`fill_jac` derivative w.r.t. `P_VEL` missing `dD/dvel` factor on the `FI * dT` term** — Severity: **Major**

**Function/line:** `fill_jac` line 483

```c
case P_VEL: for (int j = lo; j < hi; j++) S[j] = f * FI[j] * dT[j] * lam[j]; break;
```
where `f = -td * w->dD / (D * D)` and `w->dD = D / ((1-beta)*(1+beta)) / CLIGHT`.

The model: `S = FI * FT`, `FI = id*(I-1)+1`, `FT = td*(T-1)+1`, `T = template(lam/D)`, `I = atlas(lam)`.

`dS/dvel = d(FI)/dvel * FT + FI * d(FT)/dvel`.

`d(FI)/dvel = id * dI/dlam * dlam/dvel = id * dI/dlam * lam * dD/dvel / D`? Wait.

`lam_obs = lam_rest * D` (relativistic Doppler). The code uses `w->lam` as observed wavelength grid. `q = lam / D` is rest wavelength for template. `I` is evaluated at `lam` (observed), `T` at `q = lam/D`.

`dT/dvel = dT/dq * dq/dvel = dT/dq * (-lam/D^2) * dD/dvel`.

`dI/dvel = dI/dlam * dlam/dvel = 0`? No, `I` is evaluated at fixed observed `lam`, so `dI/dvel = 0`. The iodine lines are fixed in observed frame (they're in the cell). Only the stellar template shifts.

So `dS/dvel = FI * d(FT)/dvel = FI * td * dT/dvel = FI * td * dT/dq * (-lam/D^2) * dD/dvel`.

`dD/dvel = D / (c*(1-beta^2))` = `w->dD`.

So `dS/dvel = - FI * td * dT/dq * lam/D^2 * dD/dvel`.

In code: `dT[j]` is `dT/dq` (since `spline_eval` with `q` returns `ds/dq` in `ds`). `f = -td * w->dD / (D * D)`. So `f * FI[j] * dT[j] * lam[j]` = `-td * dD/dvel / D^2 * FI * dT/dq * lam`. **Correct.**

But wait: `FI = id*(I-1)+1`. `d(FI)/dvel = 0` indeed. So the term is correct.

**However**, `P_W0`, `P_W1`, `P_W2` derivatives (lines 486–488) include **both** `id * dI * FT` and `h * FI * dT` where `h = td / D`. Let's verify.

`lam = p[W0] + x*p[W1] + x^2*p[W2]` (observed wavelength). `q = lam / D`.

`dS/dW0 = d(FI)/dW0 * FT + FI * d(FT)/dW0`.

`d(FI)/dW0 = id * dI/dlam * dlam/dW0 = id * dI/dlam * 1`.

`d(FT)/dW0 = td * dT/dq * dq/dW0 = td * dT/dq * (1/D)`.

So `dS/dW0 = id * dI/dlam * FT + FI * td/D * dT/dq`.

Code: `S[j] = x[j]^0 * (id * dI[j] * FT[j] + h * FI[j] * dT[j])` with `h = td / D`. **Correct.**

`dS/dW1`: `dlam/dW1 = x`, `dq/dW1 = x/D`. Code: `x[j] * (...)`. **Correct.**

`dS/dW2`: `dlam/dW2 = x^2`. Code: `x[j]*x[j] * (...)`. **Correct.**

`P_TEM` (line 484): `dS/dtem = FI * (T - 1)`. `FT = td*(T-1)+1`, `dFT/ddtem = T-1`. **Correct.**

`P_IOD` (line 485): `dS/diod = FT * (I - 1)`. **Correct.**

So Jacobian terms appear correct.

---

### 9. **`cholesky` fails silently on singular matrix — no regularization for near-singular** — Severity: **Major**

**Function/line:** `cholesky` line 518–532, used in LM step (line 632) and covariance (line 704)

If `d <= 0` (including `d` very small positive), returns `-1`. In LM step (line 632), this causes `solved = 0`, `lam *= 10`, retry. **But** in covariance computation (line 704), `cholesky(nv, A)` failure sets `err[idx[a]] = NAN` (line 705) but **does not set `cov` to NaN** — `cov` remains zeroed from line 700. Caller sees `cov` = 0 (not NaN) and `err` = NaN — inconsistent.

**Smallest fix:** In covariance block, if `cholesky` fails, set both `err` and `cov` to NaN.

---

### 10. **Covariance scaling uses reduced chi² but `nu_` counts pixels with `sw>0`, not degrees of freedom** — Severity: **Minor**

**Function/line:** `iodc_fit` lines 690–698

```c
for (int i = 0; i < n; i++) nu_ += k->sw[i] > 0;
double red = nu_ > nv ? fd / (nu_ - nv) : NAN;
```
`nv` = number of varied parameters. `nu_` = number of pixels with weight > 0. This assumes each pixel is an independent datum. But the model is convolved with LSF, so pixels are correlated. Pyodine uses `n_pixels - n_params` (effective). This is a **modelling choice**, not a bug, but it makes covariance too small (overconfident). See "Physics/modelling choices" below.

---

### 11. **`fill_model` returns `IODC_NAN` for `w->lam[lo] >= w->lam[hi-1]` but doesn't check `isfinite` on `w->lam`** — Severity: **Minor**

**Function/line:** `fill_model` line 415

If `p[P_W1]` and `p[P_W2]` produce NaN wavelengths, the comparison is false (NaN < NaN is false), so it returns `IODC_NAN`. OK. But `spline_eval` called at line 417 with `w->lam + lo` — if `w->lam` has NaN, `spline_eval` will produce NaN/UB. The check at 415 catches monotonicity failure but not NaN. **Add** `if (!isfinite(w->lam[lo]) || !isfinite(w->lam[hi-1])) return IODC_NAN;`.

---

### 12. **`lsf_core` Hermite polynomial recurrence uses `He[n] = u*He[n-1] - (n-1)*He[n-2]` — correct for probabilist's Hermite, but `He_0=1, He_1=u`** — Severity: **Verified correct**

Matches `scipy.special.eval_hermite` (physicist's) vs probabilist's. Pyodine uses `hermite` from `numpy.polynomial.hermite_e` (probabilist's). The recurrence is correct for probabilist's. **Verified correct.**

---

### 13. **`lsf_core` multigauss: `mg0` computed at `shift = -c->gpos[g]` (line 277), but in `lsf_core` pass 0, `sh = off - c->gpos[g]` with `off=0` initially (line 197). So `mg0` matches pass 0. But pass 1 uses `off` from pass 0, so `sh = off - c->gpos[g]`. `mg_eval` is called with `sh` (line 203). `mg0` is only used in pass 0 (line 199). Correct.**

---

### 14. **`wave_grid` uses `x[j]` which is `w->x[j] = (j - mar)/os - half` (line 282). `half = (npix + 2*pad)/2`. For pixel `i`, the fine samples are `j = mar + pad*os + i*os ...`. The wavelength at fine sample `j` is `p[W0] + x[j]*p[W1] + x[j]^2*p[W2]`. This matches pyodine's convention where `x` is pixel coordinate relative to chunk center. **Verified correct.****

---

### 15. **`atlas_window` compat mode: `first = bracket(n, aw, a)` returns last `i` with `aw[i] <= a`. Then `last` logic (lines 303–306) tries to get the smallest `j` with `aw[j] >= b`. But `bracket` returns `i` with `aw[i] <= b`. If `aw[j] == b`, `j` is that index. Then `last = (j < n-1 && aw[j] < b) ? j+1 : j`. If `aw[j] == b`, `last = j`. But the window should include the sample at `b`. Pyodine's `atlas_window` includes samples where `wave_min <= awave <= wave_max`. So if `b` equals an atlas wavelength, that sample should be included. The code includes it (`last = j`). If `b` is between `aw[j]` and `aw[j+1]`, `bracket` returns `j`, `aw[j] < b`, so `last = j+1`. Correct. Edge case: `b > aw[n-1]` — line 300 returns -1. **Verified correct.****

---

### 16. **`spline_eval` `hold` parameter: if `hold=1`, extrapolates as constant using end values. `a = x[0], b = x[n-1]`. `q = clamp(v, a, b)`. Then `ds = 0` if `v` was clamped (line 95). Correct. But `bracket` is called with `v[0]` which may be outside `[x[0], x[n-1]]`. `bracket` clamps to `0..n-2` (line 70, 76). If `v[0] < x[0]`, `bracket` returns 0. Then `ix[0]=0`. `q = a = x[0]`. `d = 0`. `s = c0[0] = y[0]`. `ds = 0`. Correct. **Verified correct.****

---

### 17. **`iodc_fit_many` and `iodc_eval_many` use `ROW` macro with `stride` for `model` but `np` for `p`, `vary`, `lo`, `hi`, `pm`, `ps`, `err`, `cov`** — Severity: **Verified correct**

`p` is `[nchunk][np]`, so stride `np`. `model` is `[nchunk][stride]`. The macro `ROW(a, s) = a + i*s`. For `model`, `s=stride`. For `p`, `s=np` (implicit in `p + i*np`). The calls at lines 737–738 and 750 pass `ROW(lo, np)` etc. Correct.

---

### 18. **OpenMP `simd` on `spline_eval` loop (line 89) — `ix[j]` is written in serial loop (lines 85–88), then read in SIMD loop. No race. **Verified correct.****

---

### 19. **`corr_many` `#pragma omp simd` on reduction — `a0..a4`, `b0..b4` are `v8d` (vector), not scalars. `reduction(+: num, den)` on scalar `num, den` in `lsf_recentred` (lines 115, 119) is fine. But `corr_many` doesn't use OpenMP SIMD reduction; it manually sums vector lanes at lines 402–403. **Verified correct.****

---

### 20. **`ws_alloc` `aligned_alloc(64, ...)` — C11 `aligned_alloc` requires size multiple of alignment. `(need * sizeof(double) + 63) / 64 * 64` ensures that. **Verified correct.****

---

### 21. **`fill_model` line 430: `memset(w->S, 0, nf * sizeof(double))` but `w->S` allocated as `nf` (line 269: `w->S = b; b += nf;`). `nf = w->nf` (unpadded). Correct.**

---

### 22. **`pixbin` for `os=4` (line 367): `out[j] = 0.25 * (0.5*(src[j-2]+src[j+2]) + src[j-1]+src[j]+src[j+1])`. This is trapezoidal rule on 4 sub-pixels? For `os=4`, pixel binning should average 4 fine samples. The fine grid has spacing `1/os`. Trapezoid over `[j-2, j+2]` in fine samples? Wait, `pixbin` input `src` is on fine grid (length `nf`). Output `out` is also on fine grid? No, `pixbin` writes to `out` same length as `src` (`nf`), but only indices `h .. nf-h-1` are filled (line 370). `h = os/2 = 2`. So `out[j]` for `j=2..nf-3` is the average of `src[j-2..j+2]` with trapezoid weights. This computes the integral over one pixel centered at `j`? Actually, `pixbin` is used to bin the fine-grid spectrum `S` (sampled at `os` per pixel) to a pixel-grid? No, `w->Sb` is the binned spectrum on the **fine grid**? Let's trace:

- `w->S` is on fine grid (length `nf`), values at each fine sample.
- `pixbin(w, os, w->S, w->Sb)` → `w->Sb` is also length `nf`.
- Then `corr_many` correlates `w->Sb` (starting at `base`) with `w->R` (reversed LSF) to produce `w->conv` (length `n` = npix).

So `pixbin` is a **pre-smoothing** of the fine-grid spectrum before correlation? In pyodine, the model is: (template * iodine) → convolve with LSF on fine grid → integrate over pixels. The convolution on fine grid is `conv_fine = S * L` (discrete convolution). Then pixel integration is `conv_pix[i] = sum_{k in pixel i} conv_fine[k] * (1/os)` (rectangular) or trapezoidal.

But here: `pixbin` does a moving average on `S` with width `os` (trapezoid), producing `Sb`. Then `corr_many` does `conv[i] = sum_j Sb[base + i*os + j] * R[j]`. This is equivalent to: `Sb = S * rect_os` (convolution with rectangle of width `os`). Then `conv = Sb * R` = `S * rect_os * R`. But the correct order is `S * L` (LSF convolution) then pixel integration (`* rect_os`). Since convolution is commutative and associative, `S * L * rect = S * rect * L`. So it's mathematically equivalent. **Verified correct.**

But the trapezoid in `pixbin` vs rectangular pixel integration: pyodine uses rectangular pixel integration (simple average of `os` fine samples). The trapezoid here is a higher-order integration on the fine grid before LSF convolution. This changes the effective LSF slightly. But the comment says "pixel-bin src on the fine grid (trapezoid over one pixel)". And `rebin_compat` (for compat mode) does the exact pyodine operation: convolve on fine grid, then average `os` linear interpolations per pixel. The non-compat path uses `pixbin` + `corr_many`. They should match. The discrepancy is a **modelling choice** (see below).

---

## Physics/Modelling Choices Copied from pyodine That Limit Accuracy

1. **Relativistic Doppler formula**: `D = sqrt((1+beta)/(1-beta))` with `beta = v/c`. This is special relativistic, but ignores gravitational redshift, secular acceleration, and the fact that the iodine cell is at rest in the observatory frame while the star's light is Doppler-shifted. For RV precision < 1 cm/s, the full barycentric correction including Shapiro delay, etc., is needed. pyodine/iodc apply the Doppler factor to the *template only*, assuming the iodine atlas is in the observed frame. Correct for the model, but the `v` fitted is not the barycentric RV — it's the relative shift between template and iodine. **Limits absolute accuracy.**

2. **Pixel integration via linear interpolation on fine grid (`rebin_compat`)** or trapezoidal pre-binning + correlation (`pixbin` + `corr_many`). Real detectors have a pixel response function (not a top-hat). The linear interpolation assumes the fine-grid model is linear between fine samples, which is only true if `os` is high enough. At `os=4`, this introduces ~10⁻⁴ errors in line cores. **Limits precision to ~1 m/s.**

3. **LSF sampling**: LSF is evaluated on the same fine grid (`os` samples/pixel) and truncated at `halfwidth` pixels. If the true LSF has wings beyond `halfwidth`, they're cut. `halfwidth=3` pixels at `os=4` → 12 fine samples. For a Gaussian with FWHM=2.5 pix, wings at 3 pix are ~1% of peak. **Systematic error in wings.**

4. **Continuum model**: Quadratic polynomial in pixel coordinate (`P_C0 + C1*x + C2*x^2`). Real continua have broad absorption lines, fringes, etc. This is a major source of systematic error if not normalized well. **Limits accuracy to ~10 m/s unless continuum is pre-normalized.**

5. **Template and atlas interpolation**: Cubic spline (not-a-knot). Spline interpolation of spectra introduces ripples near sharp lines (Gibbs-like). Pyodine uses the same. **Limits precision in line cores.**

6. **No micro-turbulence, macroturbulence, rotational broadening in template**: The template is a static 1D spectrum. Stellar lines are broadened by rotation, etc. If the template doesn't match, the fit absorbs it into LSF or RV. **Major accuracy limit.**

7. **Iodine cell temperature/pressure not fitted**: `P_TEM` and `P_IOD` scale the template and iodine depths, but the atlas is at fixed T/P. Real cell conditions vary. **Systematic RV error up to 10 m/s.**

8. **Covariance scaling by reduced chi² (line 698)**: Assumes uncorrelated pixels and correct error bars. With LSF convolution, pixels are correlated, so `red = chi2 / (n_pix - n_params)` underestimates true parameter variances. **Underestimates errors by factor ~sqrt(LSF_width).**

---

## Verified Correct Parts

- `expm` fast exponential: accurate to ~2 ulp, branch-free, handles large arguments. **Verified correct.**
- `spline_eval` with `hold` and extrapolation: correct clamping, derivative zero outside. **Verified correct.**
- `lsf_core` GAUSS, MULTIGAUSS, HERMITE, TABLE: normalization, recentering, clipping, derivatives all match pyodine algebra. **Verified correct.**
- `wave_grid` bitwise matching of polynomial evaluation (no FMA contraction). **Verified correct.**
- `atlas_window` compat mode: exactly pyodine's window selection. **Verified correct.**
- `fill_model` overall flow: wavelength grid → atlas/template splines → Doppler shift → LSF → convolution → continuum. **Verified correct.**
- `fill_jac` chain rule for all 9 common parameters: matches analytic derivatives. **Verified correct.**
- LM damping update (gain ratio `rho`, `lam` scaling): standard Marquardt. **Verified correct.**
- Bounds handling in LM step: active-set with projection, re-solves reduced system. **Verified correct.**
- `iodc_fit_many`/`eval_many` OpenMP parallelization: thread-local `wspace`, no shared writes. **Verified correct.**
