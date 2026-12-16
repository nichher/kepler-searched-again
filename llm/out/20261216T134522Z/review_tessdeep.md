## Overall assessment

I would **not yet use `rules out` as an astrophysical rejection**, particularly for the weaker Kepler signals, short-period signals, or signals with appreciable ephemeris uncertainty. There are several ways for the present implementation to report more sensitivity than it actually has.

The basic likelihood-ratio algebra is right. The main problems are in constructing the data and uncertainties that go into that likelihood, calibrating the detection statistic, and carrying the Kepler posterior into TESS.

This is a static review of the supplied files. I have not run the tests, inspected actual FITS files, or inspected the imported `vet_events.load()`.

### Findings, ranked

| # | Severity | Lines | Finding |
|---|---|---|---|
| 1 | Wrong verdicts | 282–286, 330–339, 405–426, 604–613 | Injections bypass signal attenuation and data selection; recovery is optimistic |
| 2 | Wrong verdicts | 314–329, 579–586, 604–613, 666–674 | Nulls do not undergo the same preprocessing; lost-phase masking can eliminate all usable sectors |
| 3 | Wrong verdicts | 112–166, 579–586, 644–674 | Gaussian replaces the actual Kepler posterior; inadequate grid and timing-error safeguards |
| 4 | Wrong verdicts | 58–68, 170–193, 221–229 | Short-period transits contaminate their own baselines; overlapping measurements and incorrect error scaling |
| 5 | Wrong verdicts | 350–370, 652–658 | Single-transit Kepler exclusion ignores the actual measurements at the other predicted transits |
| 6 | Wrong verdicts | 267–277, 294–312 | Coverage rounding and selecting the maximum-SNR depth can change verdicts |
| 7 | Wrong verdicts / biased numbers | 240–262 | Mixture BF is not monotone in depth; the reported exclusion limit can be false |
| 8 | Wrong verdicts / biased numbers | 488–527, 531–553, 611–619 | Dilution and product selection can give substantially wrong effective depths |
| 9 | Biased numbers / potentially wrong verdicts | 101, 120–143, 244–246, 644 | Kepler SNR inconsistency, nonphysical negative-depth likelihood, and numerical BF stability |
| 10 | Biased numbers / potentially wrong verdicts | 37–38, 494–496, 547–551, 558–576 | Unverified Kepler time convention, gap-spanning binning, and pre-detrending sorting |

The patches below are intended to be applied together. Where a statistically complete correction requires more than a small patch, I distinguish a minimal safeguard from a complete solution.

---

## 1. Injections bypass the operation most likely to remove a transit

**Severity: wrong verdicts — especially false `rules out`**  
**Lines: 282–286, 330–339, 405–426, 604–613**

Currently the injected signal is added to:

```python
r = (1 - fn[ok]) / dil
```

That is, the injection is made after:

- centroid and background decorrelation;
- running-median detrending;
- clipping;
- aperture/product selection;
- dilution correction;
- noise estimation.

Consequently, the experiment tests whether the *stacking algorithm* can find a perfect box added to the final residuals. It does not test whether the actual analysis would retain that box.

The masking helps, but does not establish that this is safe:

- Line 414 silently abandons the mask when too little unmasked data remains.
- Single-transit searches use no mask at all.
- The mask does not necessarily cover the actual ephemeris posterior.
- An FFI centroid regression can absorb a signal, especially for a blended source.
- A sampled perfect box does not include finite-exposure attenuation.

There is a second problem: all 20 injections use the same realization of the noise, often at nearly identical times. For a precise ephemeris, `inj_rec` is almost a deterministic 0 or 1. It is not an estimate from 20 independent noise realizations.

### Minimal fix

Retain the original product arrays and introduce a callback that can repeat preprocessing for both injections and nulls. This patch also supplies the machinery for finding 2.

```diff
--- a/llm/facts/tessdeep/tess_deep.py
+++ b/llm/facts/tessdeep/tess_deep.py
@@ -289,1 +289,2 @@
-def analyse_periodic(ser, prior, dur, depth, noise, cad, rng, n_inj=20, n_null=50):
+def analyse_periodic(ser, prior, dur, depth, noise, cad, rng, n_inj=20, n_null=50,
+                     prepare=None):
@@ -334,2 +335,9 @@
-        s2 = inject(ser, Pg[gi], tg[gi], dur, depth)
-        di, ei, ki = stack(s2, Pg, tg, dur, noise, cad)
+        if prepare is None:
+            s2 = inject(ser, Pg[gi], tg[gi], dur, depth)
+            ni, ci = noise, cad
+        else:
+            s2, ni, ci, _ = prepare(event=(Pg[gi], tg[gi]))
+        if s2 is None:
+            inj.append(0.0)
+            continue
+        di, ei, ki = stack(s2, Pg, tg, dur, ni, ci)
@@ -589,11 +597,9 @@
-def build_tess(c, tic, ra, dec, tmag, neigh, mask_fn, dur, depth, cache, rng, log):
-    """Per sector, pick the lowest undiluted box-noise product. Returns Series of undiluted residuals and a
-    per-sector table."""
+def tess_products(tic, ra, dec, tmag, neigh, cache, log):
+    """Load products once; retain pre-detrending flux for calibration."""
     secs = tess_sectors(ra, dec)
     log(f'  TESS sectors {secs}')
     spoc = spoc_options(tic, cache)
-    T, R, S, table = [], [], [], []
+    products = {}
     for s in secs:
         opts = []
         try:
             opts += ffi_options(cutout(ra, dec, s, 13, cache), ra, dec, tmag, neigh)
@@ -602,4 +608,21 @@
         opts += spoc.get(s, [])
+        products[s] = opts
+    return products
+
+
+def build_tess(products, mask_fn, dur, depth, rng, log, period=None, event=None):
+    """Select products, optionally injecting before detrending and clipping."""
+    T, R, S, table = [], [], [], []
+    for s, opts in products.items():
         best = None
         for name, t, f, regs, dil in opts:
+            if event is not None:
+                pi, ti = event
+                dt = np.abs(((t - ti + pi / 2) % pi) - pi / 2)
+                exposure = float(np.median(np.diff(t)))
+                if not np.isfinite(exposure) or exposure <= 0:
+                    continue
+                frac = np.clip((dur / 2 - dt) / exposure + 0.5,
+                               0.0, min(1.0, dur / exposure))
+                f = f * (1.0 - depth * dil * frac)
             m = mask_fn(t)
@@ -659,1 +682,14 @@
-    tser, table = build_tess(c, tic, ra, dec, tmag, neigh, mask_fn, dur, depth, cache, rng, log)
+    products = tess_products(tic, ra, dec, tmag, neigh, cache, log)
+    period = P if kind != 'single' else None
+
+    def prepare(offset=0.0, event=None):
+        mask = lambda t: mask_fn(t, offset)
+        logger = log if offset == 0.0 and event is None else lambda _: None
+        ts, tbl = build_tess(products, mask, dur, depth, rng, logger,
+                             period=period, event=event)
+        if ts is None:
+            return None, {}, {}, tbl
+        nz, cz = sector_noise(ts, dur, mask(ts.t), rng, period=period)
+        return ts, nz, cz, tbl
+
+    tser, noise, cad, table = prepare()
@@ -666,1 +702,0 @@
-    noise, cad = sector_noise(tser, dur, mask_fn(tser.t), rng)
@@ -676,1 +711,2 @@
-        a = analyse_periodic(tser, prior, dur, depth, noise, cad, rng, n_inj, n_null)
+        a = analyse_periodic(tser, prior, dur, depth, noise, cad, rng,
+                             n_inj, n_null, prepare=prepare)
```

Here and below, the `period` and `offset` arguments are implemented in findings 2–4.

**Remaining limitation:** This is a flux-level injection, not a pixel-level injection. It does not reproduce the effect of a transit on the centroid regressors themselves, or attenuation already introduced by SPOC PDC. For difficult blends, pixel-level injections into TESScut are preferable.

I would also report two separate recovery quantities eventually:

1. **Conditional recovery:** injections drawn from the Kepler ephemeris prior, as above.
2. **Empirical completeness:** injections into many comparable off-phase locations, with matched coverage and the entire search repeated.

Only the second estimates recovery over different noise realizations. Neither is measured especially precisely with 20 trials.

---

## 2. The null is not exchangeable with the real search; lost-phase masks can discard everything

**Severity: wrong verdicts — false `backs` and false `can't test`**  
**Lines: 314–329, 579–586, 604–613, 666–674**

There are three problems here.

### A. Special treatment of the target phase

The real ephemeris receives protected windows during detrending and clipping. The null ephemerides do not.

For example, an unusually deep instrumental dip inside a protected window can survive clipping, while an otherwise identical dip at a null phase is clipped away. The resulting null distribution can be artificially clean.

Conversely, if leaving out masked data makes the baseline less stable, the real statistic can have a larger variance than its controls.

The nulls should undergo the same processing, including the product choice.

### B. Lost-phase branch is effectively unreachable in many cases

Suppose `sig_T > P/4`, as on line 674. Ignoring covariance for the moment, the mask half-width is then approximately:

\[
3.5\sigma_T+D > 0.875P+D.
\]

Every point is within \(P/2\) of some nominal transit. Therefore, the whole sector is masked.

Line 414 falls back to unmasked detrending, but `sector_noise()` still rejects boxes touching the mask. The noise becomes NaN, and line 618 rejects the sector.

Thus the code can conclude that no TESS data are usable **before it reaches the lost-phase test designed for that situation**.

### C. FAP arithmetic and offsets

- Restricting controls to \(0.15P\)–\(0.85P\) is not a uniform randomization of phase.
- The lost-phase period offsets alter the coverage, sometimes the number of events, and potentially the search geometry. They are not generally exchangeable nulls.
- `exceed / n_null` permits an estimated FAP of exactly zero.
- With 50 nulls, one exceedance currently passes `<= 0.02`, despite the docstring requiring no null as high.

For a Monte Carlo randomization test, use:

\[
p_{\rm MC}=\frac{1+\#\{T_{\rm null}\geq T_{\rm obs}\}}{N_{\rm null}+1}.
\]

### Minimal fix

Use the callback from finding 1. Randomize the full phase, reprocess the data, and decline to assign a calibrated phase FAP when phase information is lost.

```diff
--- a/llm/facts/tessdeep/tess_deep.py
+++ b/llm/facts/tessdeep/tess_deep.py
@@ -314,16 +314,20 @@
-    # nulls: shift the ephemeris by phase offsets (or by period offsets when the phase spread at TESS is large)
+    # Randomize the full phase; repeat the protected-window processing.
     P, tref = prior['P0'], prior['t0']
     lost = prior.get('lost', False)
     nl = []
     for _ in range(n_null):
-        if lost:
-            u = rng.uniform(5, 50) * prior['sig_P'] * rng.choice([-1, 1])
-            dn, en, kn = stack(ser, Pg + u, tg, dur, noise, cad)
+        u = rng.uniform(0.0, P)
+        if prepare is None:
+            sn, nn, cn = ser, noise, cad
         else:
-            u = rng.uniform(0.15, 0.85) * P
-            dn, en, kn = stack(ser, Pg, tg + u, dur, noise, cad)
+            sn, nn, cn, _ = prepare(offset=u)
+        if sn is None:
+            nl.append(0.0)
+            continue
+        dn, en, kn = stack(sn, Pg, tg + u, dur, nn, cn)
         nl.append(log_bf(dn, en, w, depth) if (kn > 0).any() else 0.0)
     nl = np.array(nl)
     out['null_lbf'] = nl.tolist()
     out['null_exceed'] = int(np.sum(nl >= out['lbf']))
-    out['fap'] = float(out['null_exceed'] / len(nl)) if len(nl) else float('nan')
+    out['fap'] = (float((1 + out['null_exceed']) / (1 + len(nl)))
+                  if len(nl) and not lost else float('nan'))
@@ -658,1 +662,1 @@
-        mask_fn = lambda t: np.zeros(len(t), bool)  # noqa: E731
+        mask_fn = lambda t, offset=0.0: np.zeros(len(t), bool)  # noqa: E731
```

The mask fallback itself is in finding 3.

This is a deliberately conservative policy for lost ephemerides: keep the BF, coverage, injections and diagnostic null statistics, but do not allow an uncalibrated period-scrambling FAP to produce `backs`.

**Test consequence:** `test_backs_and_rules_out()` currently requests `n_null=20`. With the corrected Monte Carlo p-value, even zero exceedances give \(1/21=4.76\%\). Change that test to at least 49 nulls, preferably 199.

For the actual analysis I would use at least 999 nulls if reporting a numerical FAP, with the caveat that this is a within-candidate randomization statistic, not a false-positive probability across all 50 candidates.

---

## 3. The Kepler posterior is not the prior actually used at TESS

**Severity: wrong verdicts — especially false `rules out`**  
**Lines: 112–166, 579–586, 644–674**

### What is correct

The reference epoch and covariance sign are correct.

The grid defines:

\[
T_n=t_{\rm ref}+nP.
\]

Therefore:

\[
\operatorname{Var}(T_n)=
\sigma_t^2+n^2\sigma_P^2+2n\,\operatorname{Cov}(t_{\rm ref},P).
\]

Line 670 uses the correct sign for TESS observations after Kepler. The negative cross term in the Gaussian exponent on line 164 is also correct: it comes from the inverse covariance matrix, not the propagation formula.

Multiplying the covariance by \(1.5^2\) is correct if both standard deviations are multiplied by 1.5.

The reference epoch near the middle of Kepler is a good choice. It does not eliminate covariance, but usually reduces it.

### What is wrong

**First**, line 585 omits covariance when protecting the transit windows. This can make the mask too narrow or too wide.

**Second**, the posterior returned as `post['grid']` is never used. Lines 648–673 replace it with a bivariate Gaussian having the same first two moments, with floors and inflation.

For a clean, single-mode signal that is an acceptable approximation. For sparse transits, weak signals, grid-edge solutions or competing modes, the posterior mean can be an ephemeris that fits Kepler poorly. The Gaussian can then put significant TESS prior weight where the original grid had almost none.

**Third**, neither the factor 1.5 nor the depth-scatter temperature is calibrated for timing errors. For a box with modest timing variations, the measured depth can remain almost unchanged while the timing residuals are substantial. Depth scatter is not a reliable estimator of TTV variance.

**Fourth**, the Gaussian quadrature is poorly behaved for strongly correlated parameters. For instance, with `nt=5`, the spacing in the time coordinate is \(1.75\sigma_t\). If \(\rho=0.99\), the conditional width is only \(0.141\sigma_t\). Most grid points miss the conditional ridge.

There is also a small intervals-versus-points error: to cover a range \(L\) with spacing at most \(h\), one needs \(\lceil L/h\rceil+1\) points.

### Minimal fix: correct the mask and use whitened Gaussian quadrature

```diff
--- a/llm/facts/tessdeep/tess_deep.py
+++ b/llm/facts/tessdeep/tess_deep.py
@@ -149,3 +149,8 @@
     sig_t = max(sig_t, 1e-6); sig_P = max(sig_P, 1e-9)
-    nt = max(5, int(math.ceil(2 * k * sig_t / (dur / 4))) | 1)
-    npp = max(5, int(math.ceil(2 * k * sig_P * max(n_cyc_max, 1) / (dur / 4))) | 1)
+    rho = float(np.clip(cov_tp / (sig_t * sig_P), -1.0, 1.0))
+    conditional_t = sig_t * math.sqrt(max(0.0, 1.0 - rho ** 2))
+    drift_p = sig_P * max(n_cyc_max, 1) + abs(rho) * sig_t
+    def grid_size(width):
+        return max(15, (int(math.ceil(2 * k * width / (dur / 4))) + 1) | 1)
+    nt = grid_size(conditional_t)
+    npp = grid_size(drift_p)
@@ -161,5 +166,6 @@
-    dt = np.linspace(-k * sig_t, k * sig_t, nt); dp = np.linspace(-k * sig_P, k * sig_P, npp)
-    DT, DP = np.meshgrid(dt, dp, indexing='ij')
-    rho = np.clip(cov_tp / (sig_t * sig_P), -0.99, 0.99)
-    z = (DT / sig_t) ** 2 - 2 * rho * DT * DP / (sig_t * sig_P) + (DP / sig_P) ** 2
-    w = np.exp(-z / (2 * (1 - rho ** 2))); w /= w.sum()
+    ZT, ZP = np.meshgrid(np.linspace(-k, k, nt), np.linspace(-k, k, npp),
+                         indexing='ij')
+    DP = sig_P * ZP
+    DT = conditional_t * ZT + rho * sig_t * ZP
+    w = np.exp(-0.5 * (ZT ** 2 + ZP ** 2))
+    w /= w.sum()
@@ -579,1 +585,1 @@
-def windows_mask(t, P, tref, sig_P, sig_t, dur, k=3.5):
+def windows_mask(t, P, tref, sig_P, sig_t, dur, k=3.5, cov_tp=0.0):
@@ -585,2 +591,6 @@
-    spread = k * np.sqrt(sig_t ** 2 + (n * sig_P) ** 2) + dur
-    return np.abs(t - tc) < spread
+    var = sig_t ** 2 + (n * sig_P) ** 2 + 2 * n * cov_tp
+    spread = k * np.sqrt(np.maximum(var, 0.0)) + dur
+    # No uncontaminated noise boxes exist if even the control windows
+    # cover a whole cycle. Use phase-blind processing there.
+    protect = spread + dur < P / 2
+    return protect & (np.abs(t - tc) < spread)
@@ -649,1 +659,2 @@
-        mask_fn = lambda t: windows_mask(t, P, tref, sP, st, dur)  # noqa: E731
+        mask_fn = lambda t, offset=0.0: windows_mask(
+            t, P, tref + offset, sP, st, dur, cov_tp=post['cov_tp'])
@@ -669,1 +680,1 @@
-        n_cyc = abs(tmid_tess - tref) / P
+        n_cyc = (tmid_tess - tref) / P
```

This fixes the numerical Gaussian approximation, not the assumption of Gaussianity.

### Minimal safeguard against a bad Gaussian approximation

Detect substantial mass at the final grid boundary and a posterior mean in a low-likelihood valley. Do not issue a decisive verdict in either case, or when the TESS grid had to be coarsened.

```diff
--- a/llm/facts/tessdeep/tess_deep.py
+++ b/llm/facts/tessdeep/tess_deep.py
@@ -135,1 +135,9 @@
     j = np.unravel_index(np.argmax(g2['dchi2']), g2['dchi2'].shape)
+    edge = np.zeros_like(w2, dtype=bool)
+    edge[[0, -1], :] = True
+    edge[:, [0, -1]] = True
+    im = int(np.argmin(np.abs(g2['dts'] - mt)))
+    jm = int(np.argmin(np.abs(g2['dps'] - mp)))
+    edge_mass = float(w2[edge].sum())
+    mean_loss = float((g2['dchi2'][j] - g2['dchi2'][im, jm]) / (2 * temp))
+    prior_suspect = edge_mass > 0.01 or mean_loss > LN100
@@ -140,1 +148,3 @@
     return dict(P=P0 + mp, tref=g2['tref0'] + mt, sig_P=sig_P, sig_t=sig_t, cov_tp=ctp,
+                prior_suspect=prior_suspect, grid_edge_mass=edge_mass,
+                loglike_loss_at_mean=mean_loss,
@@ -677,1 +687,4 @@
         res.update({k: v for k, v in a.items()})
+        if post['prior_suspect'] or prior['coarse']:
+            res.update(label="can't test",
+                       note='Kepler posterior or TESS integration grid requires refinement')
```

The 1% and likelihood-loss thresholds are diagnostic safeguards, not calibrated scientific thresholds.

### About the grid-step floor and ×1.5

I would **not remove either floor** pending calibration. Using a full grid step as an uncertainty floor is conservative relative to the usual uniform-within-cell quantization uncertainty of step/\(\sqrt{12}\). But it does not guarantee a conservative *physical* timing uncertainty.

The right validation is a Kepler-only hindcast: fit the first portion of Kepler and predict transit times in the withheld portion, including long-baseline extrapolations where possible. Measure the standardized timing residuals separately by period, cadence, SNR, number of transits and duration. In particular, inspect two- and three-transit candidates individually.

For materially non-Gaussian solutions, I would ultimately propagate the actual weighted two-dimensional grid, with a separately calibrated timing-error kernel, rather than rely on Gaussian moment matching.

---

## 4. The stacked errors are not calibrated for the actual measurement

**Severity: wrong verdicts — both directions**  
**Lines: 58–68, 170–193, 221–229**

There are three distinct effects.

### A. Adjacent transits contaminate the baseline

The baseline extends to:

\[
D/2+\max(1.5D,0.75\,{\rm d})
\]

on each side.

For a 0.6-day period, the baseline can contain the previous and next transit. It can also overlap the baselines of neighbouring measurements. Therefore:

- measured transit depth is attenuated;
- adjacent depth measurements share samples;
- their errors are not independent;
- the inverse-variance stack uncertainty is not generally correct.

The control-box noise should be measured using exactly the same baseline geometry as the target boxes.

### B. `sqrt(n_expected/n_in)` is not generally the correct factor

With independent point noise \(\sigma\), the estimator on line 67 has variance

\[
\operatorname{Var}(\hat d)
=\sigma^2\left(\frac{1}{N_{\rm in}}+
               \frac{1}{N_L+N_R}\right).
\]

The code scales only the first contribution, and assumes the reference box noise corresponds to exactly `dur/cad` samples.

With red noise, even this expression is incomplete. An approximately coherent noise component should not normally increase as \(1/\sqrt{N_{\rm in}}\) when points are missing.

Thus the existing scaling can be either too large or too small. The sign is not universal.

### C. Cross-sector mixing

`stack()` identifies the sector from the first in-transit point, but `local_depth()` uses all points in the box and both baselines. A box spanning a sector boundary can combine products with different cadences and noise while receiving the first sector's error.

This is particularly undesirable for a 30-minute/2-minute transition.

### Minimal fix

Use non-overlapping baseline domains, reject cross-sector measurements, and calibrate the random-box scatter after normalizing by the complete white-noise geometry. This is still an approximation to colored noise, but an improvement over the current scaling.

```diff
--- a/llm/facts/tessdeep/tess_deep.py
+++ b/llm/facts/tessdeep/tess_deep.py
@@ -169,2 +169,27 @@
 # ------------------------------------------------------------------ TESS stacking
-def sector_noise(ser, dur, mask, rng, n=400):
+def measured_boxes(ser, tc, dur, period=None):
+    """Identical geometry for calibration boxes and transit boxes."""
+    gap = max(0.25 * dur, 0.04)
+    base = max(1.5 * dur, 0.75)
+    if period is not None:
+        base = max(gap, min(base, (period - dur) / 2))
+    d, k, nl, nr, ai = ser.local_depth(tc, dur, gap=gap, base=base)
+    a = np.searchsorted(ser.t, tc - dur / 2 - base)
+    b = np.searchsorted(ser.t, tc + dur / 2 + base)
+    left = np.clip(a, 0, len(ser.t) - 1)
+    right = np.clip(b - 1, 0, len(ser.t) - 1)
+    same = (b > a) & (ser.sec[left] == ser.sec[right])
+    d = np.where(same, d, np.nan)
+    # White-noise variance relative to a complete box at unit cadence.
+    q = 1 / np.maximum(k, 1) + 1 / np.maximum(nl + nr, 1)
+    qref = 1 / dur + 1 / max(2 * (base - gap), 1e-12)
+    return d, k, nl, nr, ai, q / qref
+
+
+def sector_noise(ser, dur, mask, rng, n=400, period=None):
@@ -184,3 +209,5 @@
         tc = rng.choice(free, size=min(n, free.size), replace=False)
-        d, k, nl, nr, _ = ser.local_depth(tc, dur)
-        ok = (k >= 0.7 * dur / cad) & (nl >= 5) & (nr >= 5)
+        tc = tc + rng.uniform(-cad / 2, cad / 2, size=tc.size)
+        d, k, nl, nr, _, q = measured_boxes(ser, tc, dur, period)
+        ok = ((k >= 0
