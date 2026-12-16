## Executive summary

| Program | Most likely bottleneck | First optimization I would try |
|---|---|---|
| `glow_search.py` | Thousands of weighted harmonic fits in `search_peaks()`, especially `residual_red()` and `refine_frequency()` | Reuse the design-matrix storage and frequency-independent parts of the fits; stop calculating unused covariance matrices |
| `glow_batch.py` | Unknown until measured: S3 latency versus the above CPU work, plus three FITS opens per quarter | Measure the split, consolidate FITS opens, then tune process-level I/O overlap |
| `vet_periodic.py` | Repeated full-light-curve scans in `event_depths()` and the secondary search, plus repeated pandas rolling medians | Group transit cadences once, index secondary windows, and calculate rolling medians only where needed |

These are predictions from the source, not measured speedups. In particular, I would **not** assume that the initial Lomb–Scargle periodogram dominates the glow search.

At your current rate, the remaining 93,000 stars represent approximately **310 worker-hours**, or **6.46 hours on one 48-worker machine** at sustained throughput. A 25% reduction in elapsed time would save about 78 worker-hours.

All patches below are intended to preserve the scientific calculation, including selection order, numerical conditioning checks, grids and thresholds. I have deliberately avoided several faster but numerically different algorithms. I haven't executed these patches against your data; I would regression-test them before deploying to the remaining survey.

---

# 1. Glow search and batch

## Confirm the bottleneck first

Run this from the directory containing the scripts, substituting a representative KIC:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python -c 'import glow_batch as b, cProfile, pstats, tempfile; from astropy.timeseries import LombScargle; d=tempfile.TemporaryDirectory(); p=cProfile.Profile(); result=p.runcall(b.run_star,(1234567,d.name,[],{},6)); print(result[2:]); pstats.Stats(p).strip_dirs().sort_stats("cumulative").print_stats("fetch_star|header_facts|load_lc|analyse|periodogram|search_peaks|refine_frequency|residual_red|survives|harmonic_fit|solve_ls|joint_fit|coherence|rotation_estimate")'
```

Use a real KIC, ideally one with all quarters. Supply its known ephemerides instead of `[]` if relevant.

The important cumulative times are:

- `fetch_star`: download, threaded validation, and waiting for those threads.
- `header_facts` and `load_lc`: additional FITS work.
- `analyse`: search CPU work.
- `search_peaks` versus `periodogram`: where to spend your optimization effort.

Do not add nested cumulative times together. Also, `cProfile` on the calling thread will account for waiting for the download threads, but will not individually profile their work.

For a production-representative check, repeat the measurement with the VM otherwise busy. A single isolated worker will not reproduce network contention or memory-bandwidth pressure from 48 simultaneous workers.

### Why I suspect the harmonic fits

With the default `top=3`, `search_peaks()` can examine:

| Operation | Approximate maximum, excluding known ephemerides |
|---|---:|
| Initial refined peaks | 16 |
| Full-cadence refinement fits | 16 × 11 = 176 |
| Additional derived-frequency refinement fits | 32 × 5 = 160 |
| Full-cadence rescoring fits | 48 |
| Binned residual periodogram fits | 48 × 48 = 2,304 |
| Family-survival fits | Additional, data-dependent |

Even allowing for rejected frequencies and omitted probes, this is substantial. Each current `harmonic_fit()` constructs several long arrays, evaluates trigonometric functions, constructs a weighted matrix, computes a condition estimate, solves, inverts a matrix, and recomputes the same constant-model chi-square.

The initial periodogram, by contrast, is called **once** per star. I don't see an obvious repeated identical FFT in the supplied glow search.

## Ranked speedups

| Rank | Change | Expected benefit | Effort |
|---|---|---|---|
| 1 | Reuse harmonic fitting workspace and invariant quantities; skip unused covariance | High CPU potential | Low–medium |
| 2 | Cache family representative residuals and repeated survival decisions | Medium to high on crowded/variable stars | Low |
| 3 | Consolidate three FITS opens into one | Medium if FITS parsing is appreciable | Low |
| 4 | Increase process-level I/O overlap when measurements justify it | Potentially high wall-time benefit | Very low |
| 5 | Fit both coherence harmonics from the same quarter fits | Small but reliable | Low |

### 1. Reuse harmonic fitting work

The following patch:

- Calculates `b = y / dy` and `chi_const` once per frequency scan.
- Reuses a Fortran-order design matrix, matching the layout of the existing transposed stacked matrix.
- Calculates the phase argument once per harmonic, rather than separately for sine and cosine.
- Uses NumPy `out=` to reduce allocation and copying.
- Skips `inv(AtA)` when no caller needs the covariance.
- Retains the existing condition-number test and SVD fallback.
- Retains the explicit residual calculation for `chi_model`.

That last point is important. I would **not** replace `chi_const - chi_model` with a normal-equation quadratic-form identity here. Although algebraically equivalent, it has different cancellation behavior, which can affect peak refinement and ranking.

```diff
--- a/glow_search.py
+++ b/glow_search.py
@@ -309,3 +309,4 @@
     fl = fl[np.abs(fl - f0) > 3.0 / T]
-    p = np.array([harmonic_fit(tb, yb, db, 1.0 / fr, (1, 2))[2] for fr in fl])
+    fit = _harmonic_fitter(tb, yb, db, covariance=False)
+    p = np.array([fit(1.0 / fr)[2] for fr in fl])
     red = max(1.0, float(np.nanmedian(p)) / CHI2_4_MED) if np.any(np.isfinite(p)) else np.nan
@@ -317,3 +318,4 @@
     fs = np.clip(np.linspace(f0 - df, f0 + df, n), max(flo, 1e-6), fhi)
-    d = np.array([np.nan_to_num(harmonic_fit(t, y, dy, 1.0 / fr, (1, 2))[2], nan=-np.inf) for fr in fs])
+    fit = _harmonic_fitter(t, y, dy, covariance=False)
+    d = np.array([np.nan_to_num(fit(1.0 / fr)[2], nan=-np.inf) for fr in fs])
     j = int(np.argmax(d))
@@ -335,2 +337,2 @@
-def solve_ls(A, b):
+def solve_ls(A, b, *, covariance=True):
     """Weighted least squares on the (already weighted) design A: coefficients and covariance.
@@ -350,3 +352,3 @@
         c = np.linalg.solve(AtA, A.T @ b)
-        return c, np.linalg.inv(AtA)
+        return c, np.linalg.inv(AtA) if covariance else None
     if not cond < COND_MAX:
@@ -356,3 +358,3 @@
     c = (Vt.T @ ((U.T @ b) / sv)) / d
-    cov = (Vt.T / sv ** 2) @ Vt / np.outer(d, d)
+    cov = (Vt.T / sv ** 2) @ Vt / np.outer(d, d) if covariance else None
     return c, cov
@@ -363,13 +365,26 @@
     Returns coefficients [c0, a_h1, b_h1, ...], covariance, dchi2 vs constant."""
-    w = 2 * np.pi / P
-    cols = [np.ones_like(t)]
-    for h in harms:
-        cols += [np.cos(h * w * (t - t0)), np.sin(h * w * (t - t0))]
-    A = np.vstack(cols).T / dy[:, None]
+    return _harmonic_fitter(t, y, dy, harms, t0)(P)
+
+
+def _harmonic_fitter(t, y, dy, harms=(1, 2), t0=0.0, *, covariance=True):
+    """One reusable workspace for a serial scan of periods on fixed float64 data."""
+    dt = t - t0
+    A = np.empty((t.size, 1 + 2 * len(harms)), order='F')
+    angle = np.empty(t.size)
     b = y / dy
-    c, cov = solve_ls(A, b)
-    chi_model = np.sum((b - A @ c) ** 2)
     yb = np.sum(y / dy ** 2) / np.sum(1 / dy ** 2)
     chi_const = np.sum(((y - yb) / dy) ** 2)
-    return c, cov, chi_const - chi_model
+
+    def fit(P):
+        w = 2 * np.pi / P
+        A[:, 0] = 1.0
+        for j, h in enumerate(harms):
+            np.multiply(h * w, dt, out=angle)
+            np.cos(angle, out=A[:, 1 + 2 * j])
+            np.sin(angle, out=A[:, 2 + 2 * j])
+        np.divide(A, dy[:, None], out=A)
+        c, cov = solve_ls(A, b, covariance=covariance)
+        chi_model = np.sum((b - A @ c) ** 2)
+        return c, cov, chi_const - chi_model
+    return fit
 
```

**Numerical implications:** no intentional change of arithmetic or reduction order for the float64 light curves in these programs. Different array alignment or NumPy/BLAS dispatch could introduce last-bit differences. In particular, I would check refined frequencies before accepting this patch, rather than looking only at final rounded periods.

The workspace is local to a scan, not shared between stars, threads or processes.

### 2. Cache family-survival residuals

Lines 542–561 can repeatedly compare weaker members to the same representative. Every comparison currently refits that representative with three harmonics and reconstructs its model over approximately 65,000 cadences.

More subtly, a surviving member can be tested again when another candidate joins its family. Cache those decisions too.

Use a bounded cache local to `search_peaks()`. Four residual arrays require approximately 2 MiB per worker at 65k cadences.

```diff
--- a/glow_search.py
+++ b/glow_search.py
@@ -236,2 +236,9 @@
-def survives(t, y, dy, f_rep, f_m, red_m, zmin, dc_m=np.inf, keep_frac=0.5):
+def _rep_residual(t, y, dy, f_rep):
+    P = 1.0 / f_rep
+    c, _, _ = harmonic_fit(t, y, dy, P, (1, 2, 3))
+    return y - harmonic_model(t, c, P, 3) if np.all(np.isfinite(c)) else None
+
+
+def survives(t, y, dy, f_rep, f_m, red_m, zmin, dc_m=np.inf, keep_frac=0.5,
+             *, _rep=None):
     """True when a family member at f_m keeps z >= zmin, or at least keep_frac of its own dchi2 dc_m, after the
@@ -241,6 +248,5 @@
     it through the sampling window)."""
-    c, _, _ = harmonic_fit(t, y, dy, 1.0 / f_rep, (1, 2, 3))
-    if not np.all(np.isfinite(c)):
+    res = _rep(f_rep) if _rep is not None else _rep_residual(t, y, dy, f_rep)
+    if res is None:
         return False
-    res = y - harmonic_model(t, c, 1.0 / f_rep, 3)
     dc = harmonic_fit(t, res, dy, 1.0 / f_m, (1, 2))[2]
@@ -548,3 +554,13 @@
     cands.sort(reverse=True)
+    from functools import lru_cache
+
+    @lru_cache(maxsize=4)
+    def residual(fr):
+        return _rep_residual(t, r, dy, fr)
+
+    @lru_cache(maxsize=512)
+    def survives_pair(fr, g):
+        return survives(t, r, dy, fr, g[1], g[2], zmin, g[3], _rep=residual)
+
     picked = []
     for cd in cands:
@@ -559,3 +575,3 @@
         rep = max(group, key=lambda g: g[3])
-        keep = [g for g in group if g is not rep and survives(t, r, dy, rep[1], g[1], g[2], zmin, g[3])]
+        keep = [g for g in group if g is not rep and survives_pair(rep[1], g)]
         picked = [p_ for j, p_ in enumerate(picked) if j not in fam] + [rep] + keep
```

**Numerical implications:** none expected. The keys contain the original, unrounded frequencies and candidate tuples. No approximate matching or altered family logic.

The gain will vary considerably. A quiet star with few related peaks may see little improvement; a star with many surviving related peaks could benefit substantially.

### 3. Open each FITS file once in the batch path

At present each quarter is opened:

1. In `fetch_star.one()` to validate columns.
2. In `header_facts()` to collect CROWDSAP and CDPP.
3. In `gs.load_lc()` to read the data.

That is roughly **51 FITS opens per full-mission star**, or approximately **4.7 million opens over the remaining survey**.

The files being on `/dev/shm` helps with disk latency but does not eliminate Python and Astropy FITS parsing.

I would add an optional callback to `load_lc()` and perform validation and header collection during its existing open. Keep standalone `fetch_star()` validation enabled by default.

```diff
--- a/glow_search.py
+++ b/glow_search.py
@@ -91,2 +91,2 @@
-def load_lc(files):
+def load_lc(files, *, on_open=None):
     """Quality-0 finite PDCSAP of every quarter, normalised per quarter: dict t (BKJD), y (relative flux),
@@ -97,3 +97,5 @@
     for fn in sorted(files):
         with fits.open(fn) as h:
+            if on_open is not None:
+                on_open(fn, h[1])
             d = h[1].data
```

```diff
--- a/glow_batch.py
+++ b/glow_batch.py
@@ -43,3 +43,8 @@
-def fetch_star(kic, d, threads=6):
+def _check_lc(fn, hdu):
+    if not {'TIME', 'PDCSAP_FLUX', 'SAP_FLUX', 'SAP_QUALITY'} <= set(hdu.columns.names):
+        raise IOError(f'{os.path.basename(fn)}: missing light-curve columns')
+
+
+def fetch_star(kic, d, threads=6, *, validate=True):
     """All long-cadence FITS of one star into directory d (created). Returns paths; [] when S3 lists none."""
     from astropy.io import fits
@@ -59,5 +64,5 @@
             f.write(_get(f'{S3}/{k}'))
-        with fits.open(p) as h:
-            if not {'TIME', 'PDCSAP_FLUX', 'SAP_FLUX', 'SAP_QUALITY'} <= set(h[1].columns.names):
-                raise IOError(f'{os.path.basename(k)}: missing light-curve columns')
+        if validate:
+            with fits.open(p) as h:
+                _check_lc(p, h[1])
         return p
@@ -74,3 +79,3 @@
         try:
-            h = fits.getheader(fn, 1)
+            h = fn if isinstance(fn, fits.Header) else fits.getheader(fn, 1)
         except Exception:  # noqa: BLE001
@@ -92,8 +97,14 @@
     try:
-        files = fetch_star(kic, d, threads)
+        headers = []
+
+        def inspect(fn, hdu):
+            _check_lc(fn, hdu)
+            headers.append(hdu.header)
+
+        files = fetch_star(kic, d, threads, validate=False)
         info['n_files'] = len(files)
         if not files:
             return info, [], 'no-files', time.time() - t0
-        info['crowdsap'], info['cdpp6_ppm'] = header_facts(files)
-        lc = gs.load_lc(files)
+        lc = gs.load_lc(files, on_open=inspect)
+        info['crowdsap'], info['cdpp6_ppm'] = header_facts(headers)
         if lc is None:
```

The callback deliberately runs **before** the cadence-count filtering in `load_lc()`. Otherwise quarters rejected for insufficient good cadences would incorrectly disappear from the header medians.

Integrity checks remain, including the `SAP_FLUX` check even though glow itself doesn't use SAP.

**Numerical implications:** none expected. The same files, columns, headers, ordering, quality mask and medians are used. Error reporting can differ slightly for malformed files because validation now happens during loading rather than download; in particular, an error status can have a populated `n_files`.

One qualification: validation currently overlaps some download work. Therefore, measure the wall-time saving rather than assuming that removing two of three opens eliminates two-thirds of FITS-related wall time.

### 4. Overlap download and computation at the process level

Your current `2 * a.workers` inflight futures **do not** provide download prefetch within a worker. They simply queue additional whole-star jobs. Each worker still does:

```text
download → FITS processing → search → delete → download → ...
```

However, different workers already overlap those stages. The cheapest way to increase that overlap is to use slightly more processes than cores, **if workers are spending significant time blocked on downloads**.

No code change is necessary:

```bash
# Compare sustained throughput on equivalent representative slices:
--workers 48 --fetch-threads 6
--workers 56 --fetch-threads 6
--workers 64 --fetch-threads 4
```

A rough starting point is:

\[
N_{\rm workers}\simeq
\frac{N_{\rm cores}}{\text{fraction of worker wall time spent using CPU}}
\]

For example, if a 12-second star uses 9 CPU-seconds and spends 3 seconds waiting, 64 processes may keep 48 cores busier.

Do not increase concurrency blindly: 48 workers × 6 fetch threads already permits up to 288 simultaneous GETs, and more workers may worsen network saturation, memory bandwidth, or retry rates.

I would try this before implementing a separate download pipeline. `glow_batch.py` already exposes the necessary controls, and a more complicated pipeline would introduce cleanup, deadline and failure-handling concerns.

Also ensure these are set **before importing NumPy**:

```bash
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1
```

`OMP_NUM_THREADS=1` alone is not sufficient for every NumPy/BLAS build.

### 5. Reuse per-quarter coherence fits

At lines 618–620, you call `coherence()` twice with the same data and period but different `h`. Both calls fit **both harmonics**. Only the extraction of coefficients and covariance entries changes.

With three reported candidates and 17 quarters this removes approximately 51 redundant quarter fits per star, plus the corresponding masks and medians.

```diff
--- a/glow_search.py
+++ b/glow_search.py
@@ -461,15 +461,21 @@
-def coherence(t, y, dy, q, P, h, red, min_pts=500):
+def _quarter_fits(t, y, dy, q, P, min_pts=500):
+    for qq in np.unique(q):
+        i = q == qq
+        if i.sum() >= min_pts:
+            c, cov, _ = harmonic_fit(t[i], y[i], dy[i], P, (1, 2))
+            yield c, cov, np.median(t[i])
+
+
+def coherence(t, y, dy, q, P, h, red, min_pts=500, *, fits=None):
     """Per-quarter complex amplitude of harmonic h at period P (other harmonic fitted alongside).
     Returns n_q, reduced chi2 about the weighted mean, amplitude CV, circular phase std (deg),
     and the first-half vs second-half difference (sigma, fraction of the amplitude)."""
     harms = (1, 2)
     j = 1 + 2 * harms.index(h)
     C, E, TM = [], [], []
-    for qq in np.unique(q):
-        i = q == qq
-        if i.sum() < min_pts:
-            continue
-        c, cov, _ = harmonic_fit(t[i], y[i], dy[i], P, harms)
+    if fits is None:
+        fits = _quarter_fits(t, y, dy, q, P, min_pts)
+    for c, cov, tm in fits:
         C.append(complex(c[j], c[j + 1])); E.append(math.sqrt(0.5 * (cov[j, j] + cov[j + 1, j + 1]) * red))
-        TM.append(np.median(t[i]))
+        TM.append(tm)
     n = len(C)
@@ -617,4 +623,5 @@
         h = 1 if amp1 >= amp2 else 2
-        nq, chi, cv, pstd, hs, hf = coherence(t, r, dy, q, P, h, rd)
+        qfits = list(_quarter_fits(t, r, dy, q, P))
+        nq, chi, cv, pstd, hs, hf = coherence(t, r, dy, q, P, h, rd, fits=qfits)
         # the other harmonic too: spots can keep a stable fundamental while the P/2 term drifts, or the reverse
-        _, chi_o, cv_o, pstd_o, hs_o, hf_o = coherence(t, r, dy, q, P, 3 - h, rd)
+        _, chi_o, cv_o, pstd_o, hs_o, hf_o = coherence(t, r, dy, q, P, 3 - h, rd, fits=qfits)
```

**Numerical implications:** none expected. Same quarter order and coefficients, same subsequent reductions.

### What I would leave alone for now

- `running_median()` already decimates its expensive median evaluations.
- Astropy `fastchi2` is not obviously repeated on identical inputs.
- `rotation_estimate()` really does receive different residual light curves for different peaks.
- Changing to approximate trigonometric recurrences, a coarser probe grid, or an FFT-based replacement for the local fits would jeopardize your output constraint.

---

# 2. Transit vetter

## Confirm the bottleneck first

Use a representative cached candidate, preferably one short-period candidate and one long-period candidate:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python -c 'import vet_periodic as v, pandas, cProfile, pstats; p=cProfile.Profile(); p.runcall(v.main); pstats.Stats(p).strip_dirs().sort_stats("cumulative").print_stats("vet_periodic|rolling|median|savefig|fetch|load_lc")' one_candidate.csv --top 1 --cache lc_cache --outdir /tmp/vet-profile
```

Importing pandas before starting the profiler avoids charging its initial import to the first detrending call. Add your normal `--known` argument if applicable.

One limitation of `cProfile`: the secondary scan is inline inside `vet()`. Its array expressions may appear mainly as **self time in `vet()`**, rather than as a separately named expensive function. A high self time there is consistent with the secondary scan being expensive.

If you have `line_profiler` installed, this is particularly useful:

```bash
python -c 'import vet_periodic as v,csv; from line_profiler import LineProfiler; c=next(csv.DictReader(open("one_candidate.csv"))); files=v.fetch(int(c["kic"]),"lc_cache"); lp=LineProfiler(v.vet,v.event_depths,v.detrend); lp.runcall(v.vet,c,files); lp.print_stats()'
```

## Ranked speedups

| Rank | Change | Expected benefit | Effort |
|---|---|---|---|
| 1 | Group in-transit cadences once in `event_depths()` | Very high for short periods | Low |
| 2 | Index the secondary eclipse search by phase | High for long periods / small duty cycles | Low |
| 3 | Pack quarters for rolling median and restrict null-phase work to needed windows | Medium to high | Medium |
| 4 | Reuse filtered light curve in recursive phase-0.5 vetting; skip unused SAP detrending | Small to medium | Low |
| 5 | Cache parsed light curves, not just downloaded FITS files | High when multiple candidates share a star | Low |

The ordering is period-dependent. For long-period candidates I would expect suggestions 2 and 3 to move ahead of suggestion 1.

## 1. Replace per-transit full-array scans with stable grouping

This is the clearest algorithmic inefficiency in `vet_periodic.py`.

For every event, the original code does:

```python
m = intr & (epn == n)
```

over the **entire** light curve, then performs additional full-array operations.

For a one-day period, there can be roughly 1,400 transit numbers. Moreover, `event_depths()` is called for:

- The primary transit.
- Up to four primary null phases.
- The phase-0.5 transit.
- Up to four phase-0.5 null phases.

That can mean roughly **14,000 scans of a 65,000-element array** for one candidate, before counting the other operations inside the loop.

Instead, gather the finite in-transit cadences once and stably group them by transit number.

```diff
--- a/vet_periodic.py
+++ b/vet_periodic.py
@@ -177,11 +177,16 @@
-    intr = np.abs(ph) < 0.5 * dur
+    idx = np.flatnonzero((np.abs(ph) < 0.5 * dur) & np.isfinite(res))
+    if not idx.size:
+        return []
+    idx = idx[np.argsort(epn[idx], kind='stable')]
+    nums = epn[idx]
+    starts = np.r_[0, np.flatnonzero(nums[1:] != nums[:-1]) + 1, idx.size]
     tr = []
-    for n in np.unique(epn[intr]):
-        m = intr & (epn == n)
-        if m.sum() >= 0.5 * nin:
-            d, k = box(res, m)
-            if k < 0.5 * nin:              # window present but its cadences are NaN after detrending
-                continue
-            qs = np.unique(qt[m & np.isfinite(res)]) if qt is not None else ()
-            tr.append((n, d, sig1 * math.sqrt(nin / k), int(qs[0]) if len(qs) == 1 else -1))
+    for a, b in zip(starts[:-1], starts[1:]):
+        k = int(b - a)
+        if k < 0.5 * nin:
+            continue
+        i = idx[a:b]
+        d = -np.mean(res[i])
+        qs = np.unique(qt[i]) if qt is not None else ()
+        tr.append((nums[a], d, sig1 * math.sqrt(nin / k), int(qs[0]) if len(qs) == 1 else -1))
     return tr
```

**Why this preserves the calculation:**

- The original first coverage test counts all in-window cadences.
- Its second coverage test counts only finite residuals.
- Passing the second necessarily implies passing the first, so the first test is redundant.
- Stable sorting preserves original cadence order within each event.
- Transit numbers remain in ascending order, as with the original `np.unique`.
- Quarter assignment still uses only cadences with finite residuals.

**Numerical implications:** none expected. Each `np.mean` receives the exact same sequence of finite residuals as before.

I intentionally did not use weighted `np.bincount()` or `np.add.reduceat()` to calculate the depths. Those could be faster but can change floating-point summation order.

---

## 2. Index the secondary eclipse search instead of scanning all cadences for every box

Lines 294–302 can try **400 phases**, each requiring a floating-point modulo over all 65,000 cadences.

That is about 26 million elementwise modulo evaluations per candidate in the worst case. Floating-point modulo is a relatively expensive operation.

A sorted phase index lets you find a small superset of each box using `searchsorted()`, then apply the **original exact membership predicate** only to that subset.

```diff
--- a/vet_periodic.py
+++ b/vet_periodic.py
@@ -295,5 +295,17 @@
     best = (0.0, np.nan, np.nan)
-    for p0 in np.arange(0.1, 0.9, max(dur / P / 2, 0.002)):
-        m = np.abs(((phase - p0 + 0.5) % 1) - 0.5) < 0.5 * dur / P
+    grid = np.arange(0.1, 0.9, max(dur / P / 2, 0.002))
+    half = 0.5 * dur / P
+    if half < 0.05:
+        # No wrapping for these boxes; pad bounds, then apply the exact old test.
+        order = np.argsort(phase, kind='stable')
+        pad = half + 1e-12
+        lo, hi = np.searchsorted(phase[order], [grid - pad, grid + pad])
+    for j, p0 in enumerate(grid):
+        if half < 0.05:
+            i = order[lo[j]:hi[j]]
+            m = np.abs(((phase[i] - p0 + 0.5) % 1) - 0.5) < half
+            m = np.sort(i[m])
+        else:
+            m = np.abs(((phase - p0 + 0.5) % 1) - 0.5) < half
         dd, k = box(res, m)
         if k >= nin:
```

The existing `box()` works with either Boolean masks or integer indices.

There are three deliberate safeguards here:

1. **No change to the phase grid.**
2. The `1e-12` is padding on the preliminary index lookup, not a change to the box boundary. The original predicate still makes the decision.
3. `np.sort(i[m])` restores original cadence order before averaging.

For wide boxes, where phase wrapping could matter and there are relatively few grid positions anyway, the code retains the original implementation.

**Numerical implications:** none expected. In particular, this preserves box membership near floating-point boundaries, reduction order, and the original first-winner behavior when two box significances tie.

A prefix-sum implementation would be faster still, but I would reject it under your identical-output requirement because both summation order and cancellation behavior would change.

---

## 3. Pack quarter rolling medians; calculate null-phase trends only where used

For a candidate with all checks available, the current program can calculate:

| Detrending | Calls |
|---|---:|
| Primary PDC and SAP | 2 |
| Primary null phases | 4 |
| Wings | 1 |
| Centroids | 2 |
| Recursive phase-0.5 PDC and SAP | 2 |
| Recursive null phases | 4 |
| **Total** | **15** |

Each call currently creates a separate pandas Series and rolling object for approximately 17 quarters, for up to **255 pandas rolling operations per candidate**.

Also, for null phases, you calculate a median trend at every cadence, although only the trend at cadences in the null transit window is subsequently used.

I would keep pandas' rolling median algorithm, but:

- Pack quarters into one array, separated by enough NaNs that their centered windows never overlap.
- Precompute the packed positions for a given quarter assignment and window.
- For null phases, retain only the union of the complete median windows needed to calculate the requested transit cadences.

The following patch also implements suggestion 4, since both changes touch the recursive call.

```diff
--- a/vet_periodic.py
+++ b/vet_periodic.py
@@ -128,12 +128,45 @@
 def detrend(t, x, qt, intr, win_d):
     """x / running median (or x - running median for centroids: caller decides), per quarter,
     with in-transit cadences excluded from the median."""
+    return _roller(qt, win_d)(x, intr)
+
+
+def _roller(qt, win_d):
+    """Reusable quarter layout; optional sparse output with complete rolling windows."""
     import pandas as pd
-    trend = np.full(x.size, np.nan)
     w = max(5, int(round(win_d / CAD)) | 1)
-    for qn in np.unique(qt):
-        s = qt == qn
-        y = x[s].copy(); y[intr[s]] = np.nan
-        trend[s] = pd.Series(y).rolling(w, center=True, min_periods=max(3, w // 4)).median().to_numpy()
-    return trend
+    h = w // 2
+    minp = max(3, w // 4)
+    order = np.argsort(qt, kind='stable')
+    q = qt[order]
+    pos = np.empty(q.size, dtype=np.intp)
+    if q.size:
+        groups = np.cumsum(np.r_[True, q[1:] != q[:-1]])
+        pos[order] = np.arange(q.size) + groups * h
+
+    def roll(x, intr, need=None):
+        result = np.full(x.size, np.nan)
+        if x.size < minp:
+            return result
+        y = np.full(pos.max() + h + 1, np.nan)
+        y[pos] = x
+        y[pos[intr]] = np.nan
+        take = pos
+        if need is not None:
+            # Keep the union of [centre-h, centre+h] for requested centres.
+            take = pos[need]
+            if not take.size:
+                return result
+            delta = np.zeros(y.size + 1, dtype=np.int32)
+            delta[take - h] = 1
+            delta[take + h + 1] -= 1
+            use = np.cumsum(delta[:-1]) > 0
+            take = np.cumsum(use)[take] - 1
+            y = y[use]
+        med = pd.Series(y).rolling(w, center=True, min_periods=minp).median().to_numpy()
+        if need is None:
+            return med[take]
+        result[need] = med[take]
+        return result
+    return roll
 
@@ -195,7 +228,5 @@
-def vet(c, files, others=(), _lc=None, _sub=False):
-    P = float(c['period_d']); ep = float(c['epoch_mjd']); dur = float(c['duration_h']) / 24
-    raw = _lc if _lc is not None else load_lc(files)
+def _prepare(raw, P, others, win):
     lc = dict(raw)
     t, q, qt = lc['t'], lc['q'], lc['qt']
     good = (q == 0) & np.isfinite(t) & np.isfinite(lc['pdc'])
     om, n_other = other_mask(t, P, others)
@@ -204,14 +235,22 @@
     for k in lc:
         lc[k] = lc[k][good]
+    return lc, n_other, n_masked, _roller(lc['qt'], win)
+
+
+def vet(c, files, others=(), _lc=None, _sub=False, _prepared=None):
+    P = float(c['period_d']); ep = float(c['epoch_mjd']); dur = float(c['duration_h']) / 24
+    win = max(1.0, 4 * dur)
+    if _prepared is None:
+        raw = _lc if _lc is not None else load_lc(files)
+        _prepared = _prepare(raw, P, others, win)
+    lc, n_other, n_masked, roll = _prepared
     t, qt = lc['t'], lc['qt']
     ph = (t - ep + 0.5 * P) % P - 0.5 * P              # days from the nearest transit centre
     epn = np.round((t - ep) / P).astype(int)           # transit number
     intr = np.abs(ph) < 0.5 * dur
     mask = np.abs(ph) < 1.0 * dur                       # excluded from the trend
-    win = max(1.0, 4 * dur)
-    res = lc['pdc'] / detrend(t, lc['pdc'], qt, mask, win) - 1
-    sres = lc['sap'] / detrend
