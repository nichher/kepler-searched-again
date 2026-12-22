**Findings**

---

### 1. Template spline evaluated with `hold=1` (clamp at edges) while no wavelength margin is provided for the template
**File/line:** `llm/facts/iodv/iodk_kernel.h:243`  
**Code:** `iodk_spline(k->tn, k->tx, k->tc, nf, w->q, w->T, w->dT, 1);`  
**Status:** CONFIRMED  

**Problem:** The stellar template spline is called with `hold=1`, which clamps the evaluation to the template knot boundaries and zeroes the derivative outside. The host preparation (`iodk_prepare`) extends the *iodine atlas* window by ±0.15 Å (≈8 km/s) but does **not** extend the template knots. If the Doppler shift during fitting pushes the template evaluation beyond the supplied `twave` range, the template value is clamped and its derivative vanishes, creating a discontinuity in the model gradient w.r.t. velocity (and W0/W1/W2). The LM optimiser can stall at this artificial boundary or converge to a biased velocity.

**Concrete failure case:** A chunk whose template covers exactly the observed wavelength range (no extra margin). A true velocity shift of +5 km/s moves the blue end of the fine grid past the first template knot. The template is clamped, the velocity derivative drops to zero, and the fit stops short.  
**Velocity error:** Up to the shift that hits the boundary (hundreds of m/s; not precisely estimated without data).  

---

### 2. Levenberg–Marquardt predicted reduction is twice the standard definition, breaking the damping update logic
**File/line:** `llm/facts/iodv/iodk_kernel.h:463–474`  
**Code:**  
```c
pred -= da * (2 * g[act[a]] + hh);   // pred = -2(gᵀd + ½dᵀHd)
rho = pred > 0 ? (f0 - f1) / pred : 0.5;
z = 2 * rho - 1;
fac = 1 - z * z * z;
lam *= rho > 0.75 ? 0.05 : fac > 1.0/3 ? fac : 1.0/3;
```  
**Status:** CONFIRMED  

**Problem:** The quadratic model prediction for the cost reduction is `pred_std = -(gᵀd + ½dᵀHd)`. The code computes `pred = -2(gᵀd + ½dᵀHd) = 2·pred_std`. The ratio `rho = (f0-f1)/pred` is therefore **half** the standard LM ratio. The update thresholds (`rho > 0.75`, `fac > 1/3`) are calibrated for the standard ratio. With the halved ratio, a perfectly quadratic step gives `rho ≈ 0.5` (standard `rho=1`), so the aggressive `lam *= 0.05` branch is never taken, and `fac ≈ 1` leaves lambda nearly unchanged. Damping adapts too slowly, causing over-damping (slow convergence) or under-damping (overshoot) depending on the initial `lam0`.

**Concrete failure case:** A well-conditioned chunk where the model is nearly quadratic. Standard LM would reduce lambda quickly; here lambda stays high, requiring many extra iterations or failing to converge within `maxiter`.  
**Velocity error:** Indirect—may cause non-convergence or convergence to a wrong minimum if combined with other issues; not directly quantified.  

---

### 3. Fit returns `IODK_OK` (converged) when no downhill step is found but at least one trial was evaluated
**File/line:** `llm/facts/iodv/iodk_kernel.h:487–489`  
**Code:**  
```c
if (!accepted) {
    st = evaluated ? IODK_OK : IODK_MAXIT;
    break;
}
```  
**Status:** CONFIRMED  

**Problem:** If all 40 damping tries fail to produce a downhill step (`f1 > f0` for every evaluated trial), but at least one trial did not return NaN (`evaluated > 0`), the routine claims convergence (`IODK_OK`) instead of reporting failure (`IODK_MAXIT`). This can happen when the gradient is non-zero but numerical noise or ill-conditioning makes every LM step increase χ². The fit stops at a non-stationary point and reports success.

**Concrete failure case:** An ill-conditioned chunk (e.g., weak iodine lines, high continuum) where the Hessian is nearly singular. The computed LM step is dominated by noise; every trial increases χ², but the model evaluates without error. The fit terminates with `status=IODK_OK` and a velocity offset determined by the last rejected step.  
**Velocity error:** Potentially large (km/s) if the fit stops far from the true minimum; not estimated.  

---

### 4. Wavelength solution monotonicity checked only at the two ends of the fine grid
**File/line:** `llm/facts/iodv/iodk_kernel.h:235`  
**Code:** `if (!(w->lam[0] < w->lam[1]) || !(w->lam[nf-2] < w->lam[nf-1])) return IODK_NAN;`  
**Status:** SUSPECTED  

**Problem:** For a quadratic wavelength solution (`W2 ≠ 0`), `w->lam` can be non-monotonic in the interior (a parabola turning around). The check only verifies the first and last intervals. A folded wavelength solution maps multiple pixels to the same wavelength, producing an unphysical model that the fit could exploit.

**Concrete failure case:** `W2` large and negative with `W1` positive; the wavelength increases then decreases across the chunk. The turning point lies inside the fine grid. The atlas spline is evaluated at folded wavelengths, creating a model that can fit the data with a wildly wrong velocity.  
**Velocity error:** Could be km/s if bounds on `W2` are loose; not estimated.  

---

### 5. Atlas spline coefficients divided by the *window mean* while template coefficients divided by the *full-chunk mean*
**File/line:** `llm/facts/iodv/iodk_host.h:88–91` vs `92–96`  
**Code:**  
```c
for (j = f; j < f + m; j++) s += aflux[j]; s /= m;  // atlas: mean over window knots
...
for (j = 0; j < ntem; j++) s += tflux[...]; s /= ntem;  // template: mean over all ntem points
```  
**Status:** SUSPECTED  

**Problem:** The atlas normalisation uses only the `m` knots selected for the chunk’s window, while the template uses all `ntem` points for that chunk. If the atlas window is a subset of the full atlas range (typical), the two means differ. The model `FI = id·(I-1)+1`, `FT = td·(T-1)+1` assumes both `I` and `T` have continuum 1. A mismatch in the normalisation means the product `FI·FT` has a continuum offset that the polynomial continuum must absorb, potentially coupling the depth parameters (`id`, `td`) to the continuum coefficients and biasing the velocity.

**Concrete failure case:** Atlas window covers a region with deeper iodine lines than the atlas average, while the template chunk covers a region with weaker stellar lines. The normalisation mismatch introduces a spurious slope in the product continuum.  
**Velocity error:** Not estimated; likely < 10 m/s but systematic.  

---

## Three fixes to do first + verification tests

| # | Fix | Test to prove/disprove |
|---|-----|------------------------|
| 1 | **Extend template knots in `iodk_prepare` by the same ±0.15 Å margin used for the atlas** (or change template `hold=0` with extrapolation, but margin is safer). In `iodk_host.h` line 66–76, compute `first_t`, `last_t` for the template using `window[i] ± 0.15` and build the spline on that extended range. | **Test:** Create a synthetic chunk where the template exactly covers the observed range. Inject a +5 km/s shift. Before fix: fit returns a velocity < +5 km/s (clamped). After fit: velocity recovers +5 km/s within < 1 m/s. |
| 2 | **Correct the predicted reduction in LM** to the standard `pred = -(gᵀd + ½dᵀHd)`. In `iodk_kernel.h` line 463–469, change the accumulation to `pred -= da * (g[act[a]] + 0.5 * hh);` and adjust `rho = pred > 0 ? (f0-f1)/pred : 0.5;` (thresholds `0.75`, `1/3` are then correct for standard LM). | **Test:** Run a well-conditioned synthetic chunk (high S/N, strong iodine) with a known velocity. Measure the number of LM iterations to converge (`ftol=1e-10`). Before fix: iterations > 30 or `maxiter` hit. After fix: iterations ≈ 8–12 (typical for LM). Also verify that `lam` decreases smoothly when `rho > 0.75`. |
| 3 | **Change the “no downhill step” status to `IODK_MAXIT`** (or a new `IODK_NOSTEP`) regardless of `evaluated`. In `iodk_kernel.h` line 487–489, replace with `st = IODK_MAXIT;`. | **Test:** Construct an ill-conditioned chunk (e.g., flat continuum, no iodine lines) where the Hessian is singular. Run the fit. Before fix: returns `IODK_OK` with a finite but wrong velocity. After fix: returns `IODK_MAXIT` (or `IODK_SINGULAR`), and the velocity is marked NaN. |
