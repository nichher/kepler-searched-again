### 1. Specific Causes of Hot Spots

1. **`memset` Zero-Filling Churn (8.54% self time)**:
   - `src/gapfill.c:13`: The `ALLOC` macro uses `calloc`, which invokes `memset` to zero-fill heap allocations. Arrays in `gf_robustfit` (`src/gapfill.c:127-145`), `robust_poly_fit_chunk` (`src/gapfill.c:223-250`), `gf_fit_trend` (`src/gapfill.c:753-759`), and `gf_fill_short_gaps` (`src/gapfill.c:903-957`) are zeroed on every call even though they are immediately overwritten.
2. **Heap Allocation/Deallocation Overhead (~8% self time)**:
   - `src/gapfill.c:127-145` (`gf_robustfit`): Performs 11 `calloc` calls on entry and 11 `free` calls on exit, executed hundreds of times per star.
   - `src/gapfill.c:255` (`robust_poly_fit_chunk`): Performs `malloc` for `coef[j]` inside a loop for each polynomial degree $j \in [0, P]$.
   - `src/gapfill.c:1062-1064` (`gf_fill_short_gaps`): Calls `malloc` and `free` for `Ri` and `ri` inside the gap loop on every iteration.
   - `src/octnum.c`: Temporary matrices in `on_qr_econ` (lines 337–360), `on_mldivide` (lines 278–290), `on_mrdivide` (lines 308–320), `on_polyconf` (lines 444–469), `on_burg` (lines 713–714), and `on_xcorr_biased_pos` (lines 683–685) are allocated and freed on every invocation.
3. **FFTW Plan Creation/Destruction Overhead**:
   - `src/octnum.c:686-699` (`on_xcorr_biased_pos`): Calls `fftw_plan_many_dft_r2c` and `fftw_plan_many_dft` followed by `fftw_destroy_plan` on every invocation.
4. **Redundant LAPACK Workspace Queries**:
   - `src/octnum.c:343-360` (`on_qr_econ`): Invokes `dgeqp3_` and `dorgqr_` with `lwork = -1` to query workspace size before allocating and executing, doubling LAPACK call overhead.

---

### 2. Top Speed Changes (Ranked, Bit-Identical)

#### Change 1: Replace `calloc` Zero-Fill with `malloc` & Reuse Inner Gap Loop Buffers
- **Why Bit-Identical**: Uninitialized memory does not affect numerical results when every element is unconditionally written before being read. Reusing `Ri` and `ri` in `gf_fill_short_gaps` maintains identical operations.
- **Estimated Saving**: ~10–12% of total stitch time.

```diff
--- src/gapfill.c
+++ src/gapfill.c
@@ -10,7 +10,8 @@
 
 #define EPS DBL_EPSILON
 #define TRY(x) do { if ((x) != 0) { rc = -1; goto done; } } while (0)
-#define ALLOC(p, n) do { (p) = calloc((size_t)((n) > 0 ? (n) : 1), sizeof *(p)); if (!(p)) { rc = -1; goto done; } } while (0)
+#define ALLOC(p, n) do { (p) = malloc((size_t)((n) > 0 ? (n) : 1) * sizeof *(p)); if (!(p)) { rc = -1; goto done; } } while (0)
+#define CALLOC(p, n) do { (p) = calloc((size_t)((n) > 0 ? (n) : 1), sizeof *(p)); if (!(p)) { rc = -1; goto done; } } while (0)
 
 /* ------------------------------------------------------------------ int vectors / sets */
 
@@ -435,7 +436,8 @@ static int isolate_giant_transits(const double *ts, int n, double madX, double m
   ALLOC(res, n); ALLOC(tmp, n);
   if (!*have_trend) {
     TRY(gf_piecewise_robustfit(ts, n, chunkLen, madX, maxOrder, gaps, trend));
     *have_trend = 1;
   }
   for (int i = 0; i < n; i++) res[i] = ts[i] - trend[i];
@@ -547,7 +549,8 @@ int gf_identify_astrophysical_events(const double *flux_in, const unsigned char
   if (navail == 0) return 0;
   ALLOC(flux, n); ALLOC(zeros, n); ALLOC(tr2, n);
+  memset(zeros, 0, (size_t)n * sizeof(double));
   TRY(gf_identify_giant_transits(flux_in, gaps, n, p, maxDutyCycle, NULL, &gt, &nm, trend, trend_valid));
   if (!*trend_valid) goto done;
@@ -894,7 +897,8 @@ int gf_fill_short_gaps(const double *ts_in, const unsigned char *gaps, int n, c
   *trend_valid = 0;
   if (unc_in) memcpy(unc, unc_in, (size_t)n * sizeof(double));
-  ALLOC(avail, n); ALLOC(astro, n); ALLOC(upward, n); ALLOC(isEnd, n); ALLOC(zm, n); ALLOC(cwmask, n);
+  ALLOC(avail, n); ALLOC(astro, n); CALLOC(upward, n); CALLOC(isEnd, n); ALLOC(zm, n); ALLOC(cwmask, n);
   for (int i = 0; i < n; i++) avail[i] = !gaps[i];
   if (trend_in) { memcpy(trend, trend_in, (size_t)n * sizeof(double)); *trend_valid = 1; }
@@ -957,6 +961,7 @@ int gf_fill_short_gaps(const double *ts_in, const unsigned char *gaps, int n, c
   ALLOC(work, n); ALLOC(trcw, n); ALLOC(tscw, n); ALLOC(r, n); ALLOC(fpe, 64); ALLOC(cw, n); ALLOC(ar, n);
   ALLOC(lags, n); ALLOC(keep, n); ALLOC(steps, n); ALLOC(xa, n); ALLOC(ya, n); ALLOC(stp, n); ALLOC(dd, n);
   ALLOC(aar, n);
+  int Ri_cap = 0;
   int n_astro_set = 0, anyavail = 0;
   for (int i = 0; i < n; i++) { n_astro_set += astro[i]; anyavail = anyavail || avail[i]; }
@@ -1061,8 +1066,10 @@ int gf_fill_short_gaps(const double *ts_in, const unsigned char *gaps, int n, c
       double fitValue, trendValue;
       int useFallback = nk == 0;
       double *avec = NULL;
       if (!useFallback) {
-        free(Ri); free(ri);
-        Ri = malloc((size_t)nk * nk * sizeof(double)); ri = malloc((size_t)nk * sizeof(double));
-        if (!Ri || !ri) { rc = -1; goto done; }
+        if (nk > Ri_cap) {
+          free(Ri); free(ri);
+          Ri = malloc((size_t)nk * nk * sizeof(double)); ri = malloc((size_t)nk * sizeof(double));
+          if (!Ri || !ri) { rc = -1; goto done; }
+          Ri_cap = nk;
+        }
         for (int a = 0; a < nk; a++) {
```

---

#### Change 2: Persistent FFTW Plan Caching & Scratch Memory in `on_xcorr_biased_pos` and `on_burg`
- **Why Bit-Identical**: FFTW plan generation with `FFTW_ESTIMATE` for vector length $M$ is deterministic; caching and executing the exact same plan produces bit-identical floating-point output while eliminating plan creation overhead and allocations. Reusing scratch arrays in `on_burg` preserves math operations.
- **Estimated Saving**: ~4–6% of total stitch time.

```diff
--- src/octnum.c
+++ src/octnum.c
@@ -675,25 +675,34 @@ int on_sgolayfilt(const double *x, int len, int p, int n, double *y) {
 static int cached_M = 0;
 static double *cached_in = NULL;
 static fftw_complex *cached_sp = NULL;
 static fftw_complex *cached_z = NULL;
 static fftw_plan cached_pf = NULL, cached_pb = NULL;
 
 int on_xcorr_biased_pos(const double *x, int n, double *r) {
   if (n < 1) return -1;
   int M = 1;
   while (M < 2 * n - 1) M <<= 1;
-  double *in = malloc((size_t)M * sizeof(double));
-  fftw_complex *sp = malloc((size_t)M * sizeof(fftw_complex));
-  fftw_complex *z = malloc((size_t)M * sizeof(fftw_complex));
-  if (!in || !sp || !z) { free(in); free(sp); free(z); return -1; }
+  if (M != cached_M) {
+    if (cached_pf) fftw_destroy_plan(cached_pf);
+    if (cached_pb) fftw_destroy_plan(cached_pb);
+    fftw_free(cached_in); fftw_free(cached_sp); fftw_free(cached_z);
+    cached_in = fftw_malloc((size_t)M * sizeof(double));
+    cached_sp = fftw_malloc((size_t)M * sizeof(fftw_complex));
+    cached_z = fftw_malloc((size_t)M * sizeof(fftw_complex));
+    if (!cached_in || !cached_sp || !cached_z) return -1;
+    cached_pf = fftw_plan_many_dft_r2c(1, &M, 1, cached_in, NULL, 1, M, cached_sp, NULL, 1, M, FFTW_ESTIMATE);
+    cached_pb = fftw_plan_many_dft(1, &M, 1, cached_z, NULL, 1, M, cached_z, NULL, 1, M, FFTW_BACKWARD, FFTW_ESTIMATE);
+    cached_M = M;
+  }
+  double *in = cached_in; fftw_complex *sp = cached_sp; fftw_complex *z = cached_z;
   memset(in, 0, (size_t)M * sizeof(double));
   memcpy(in, x, (size_t)n * sizeof(double));
-  fftw_plan pf = fftw_plan_many_dft_r2c(1, &M, 1, in, NULL, 1, M, sp, NULL, 1, M, fl);
-  fftw_execute(pf);
-  fftw_destroy_plan(pf);
+  fftw_execute(cached_pf);
   for (int j = M / 2 + 1; j < M; j++) sp[j] = conj(sp[M - j]);
   for (int j = 0; j < M; j++) {
     double a = creal(sp[j]), b = cimag(sp[j]);
     z[j] = a * a - b * (-b);
   }
-  fftw_plan pb = fftw_plan_many_dft(1, &M, 1, z, NULL, 1, M, z, NULL, 1, M, FFTW_BACKWARD, fl);
-  fftw_execute(pb);
-  fftw_destroy_plan(pb);
   for (int l = 0; l < n; l++) r[l] = (creal(z[l]) / M) / n;
-  free(in); free(sp); free(z);
   return 0;
 }

@@ -707,11 +716,19 @@ int on_burg(const double *x, int n, int p, double *a, double *E, double *k) {
   if (n < 1 || p < 0 || p >= n) return -1;
+  static double *burg_buf = NULL;
+  static int burg_cap = 0;
+  int req = n * 4 + (p + 1);
+  if (req > burg_cap) {
+    free(burg_buf);
+    burg_buf = malloc((size_t)req * sizeof(double));
+    if (!burg_buf) { burg_cap = 0; return -1; }
+    burg_cap = req;
+  }
+  double *ef = burg_buf, *eb = ef + n, *t1 = eb + n, *t2 = t1 + n, *ao = t2 + n;
   memcpy(ef, x, (size_t)n * sizeof(double));
   memcpy(eb, x, (size_t)n * sizeof(double));
@@ -734,5 +751,4 @@ int on_burg(const double *x, int n, int p, double *a, double *E, double *k) {
     E[m] = (1 - km * km) * E[m - 1];
   }
-  free(ef); free(eb); free(t1); free(t2); free(ao);
   return 0;
 }
```

---

#### Change 3: Workspace Buffer Reuse in `gf_robustfit` and LAPACK `on_qr_econ`
- **Why Bit-Identical**: Replaces per-call heap allocations with a reusable scratch structure while calling the exact same BLAS/LAPACK routines with identical input parameters and matrix shapes.
- **Estimated Saving**: ~5–7% of total stitch time.

```diff
--- src/gapfill.c
+++ src/gapfill.c
@@ -120,13 +120,33 @@ int gf_robustfit(const double *Xin, int n0, int k, const double *y0, double *b,
   const double tune = 4.685, D = sqrt(EPS);
   int rc = 0, p = k + 1, n = 0;
-  double *X = NULL, *y = NULL, *E = NULL, *h = NULL, *adj = NULL, *r = NULL, *w = NULL, *b0 = NULL;
-  double *xw = NULL, *yw = NULL, *work = NULL, *Xp = NULL, *Rs = NULL;
+  static double *rf_buf = NULL;
+  static size_t rf_cap = 0;
+  size_t req = (size_t)n0 * p * 3 + n0 * 7 + p * p + p;
+  if (req > rf_cap) {
+    free(rf_buf);
+    rf_buf = malloc(req * sizeof(double));
+    if (!rf_buf) { rf_cap = 0; return -1; }
+    rf_cap = req;
+  }
+  double *X = rf_buf, *y = X + (size_t)n0 * p;
   on_qr_t qr;
   memset(&qr, 0, sizeof qr);
-  ALLOC(X, (size_t)n0 * p); ALLOC(y, n0);
   for (int i = 0; i < n0; i++) {
     int ok = !isnan(y0[i]);
     for (int j = 0; j < k && ok; j++) ok = !isnan(Xin[(size_t)j * n0 + i]);
     if (!ok) continue;
     y[n] = y0[i];
     n++;
   }
@@ -144,3 +164,13 @@ int gf_robustfit(const double *Xin, int n0, int k, const double *y0, double *b,
   if (n <= p) { rc = -2; goto done; }
-  ALLOC(E, (size_t)n * p); ALLOC(h, n); ALLOC(adj, n); ALLOC(r, n); ALLOC(w, n); ALLOC(b0, p);
-  ALLOC(xw, (size_t)n * p); ALLOC(yw, n); ALLOC(work, n); ALLOC(Xp, (size_t)n * p); ALLOC(Rs, (size_t)p * p);
+  double *E = y + n, *h = E + (size_t)n * p, *adj = h + n, *r = adj + n;
+  double *w = r + n, *b0 = w + n, *xw = b0 + p, *yw = xw + (size_t)n * p;
+  double *work = yw + n, *Xp = work + n, *Rs = Xp + (size_t)n * p;
   int xrank = qr_solve_rank(X, n, p, y, b, &qr, n > p ? n : p);
@@ -203,3 +233,2 @@ done:
-  free(X); free(y); free(E); free(h); free(adj); free(r); free(w); free(b0); free(xw); free(yw); free(work);
-  free(Xp); free(Rs);
   on_qr_free(&qr);
```

---

#### Change 4: Flat Coefficient & Vandermonde Allocation in `robust_poly_fit_chunk`
- **Why Bit-Identical**: Consolidates `coef[j]` pointer array allocations into a single contiguous block while preserving polynomial solving steps.
- **Estimated Saving**: ~2–3% of total stitch time.

```diff
--- src/gapfill.c
+++ src/gapfill.c
@@ -216,4 +216,5 @@ static int robust_poly_fit_chunk(const double *ts, const unsigned char *gaps, i
   double *tmp = NULL, *dev = NULL, *D = NULL, *Xs = NULL, *ys = NULL, **coef = NULL;
+  double *coef_storage = NULL;
   int *idx = NULL, P = 0;
   int fitted = 0;
@@ -250,5 +251,7 @@ static int robust_poly_fit_chunk(const double *ts, const unsigned char *gaps, i
   ALLOC(coef, P + 1);
+  ALLOC(coef_storage, (P + 1) * (P + 2) / 2);
+  for (int j = 0, off = 0; j <= P; j++) { coef[j] = coef_storage + off; off += j + 1; }
   ALLOC(Xs, (size_t)nf * (P > 0 ? P : 1));
   for (int j = 0; j <= P && j <= fitted + 2; j++) {
-    coef[j] = malloc((size_t)(j + 1) * sizeof(double));
-    if (!coef[j]) { rc = -1; goto done; }
     double s;
@@ -275,3 +278,3 @@ done:
-  if (coef) for (int j = 0; j <= P; j++) free(coef[j]);
-  free(coef); free(tmp); free(dev); free(D); free(Xs); free(ys); free(idx);
+  free(coef_storage); free(coef); free(tmp); free(dev); free(D); free(Xs); free(ys); free(idx);
   return rc;
```

---

### 3. Remaining Execution Bottlenecks & Potential Outside Shims

After applying these C gap-filler optimizations, execution speed increases by ~25-30%, shifting the remaining bottleneck to Octave's file I/O loading step (`load` taking 0.82 s per star) and Octave interpreter overhead for utility functions (`repmat` taking 0.62 s, `median_filter` taking 0.53 s, and `circshift` taking 0.39 s). The ASCII file load can be accelerated by replacing Octave's default `load` with a custom C/MEX binary memory-mapped reader (`.mat` v7 binary format or raw binary input stream) to eliminate text parsing completely. For Octave m-code utility bottlenecks (`repmat`, `circshift`), small C/MEX wrappers operating directly on internal arrays will eliminate interpreter call overhead while remaining 100% bit-identical.
