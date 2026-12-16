## 1. Findings

**The best opportunity is the repeated deterministic part of `gf_fit_trend`, not caching Burg by window boundaries.** There is also a straightforward way to remove almost all heap activity from the 145k robustfit QR solves without changing the LAPACK calls.

All line numbers below refer to the supplied, already-optimized sources. The diffs are against those sources, not against the pre-optimization revision. I haven't compiled or benchmarked them; the savings are estimates, and the diffs need your existing bitwise gates.

### Repeated and discarded work in the gap filler

| Location | Finding |
|---|---|
| `gapfill.c:933–936`; `fill_short_gaps.m:213–217` | The two full-series autocorrelations have identical inputs when there are no surviving astro events. Reuse `wWith` in that case. |
| `gapfill.c:983–1018,1103–1122`; m:292–357,463–494 | **Do not cache by `(lo,hi)` alone.** Each fill modifies `ts`, availability, and potentially the astro mask. Even equal endpoints do not imply equal `tscw`. Within an ordinary gap the existing code already reuses `r` and FPE until a rebuild is required. |
| `gapfill.c:1005–1009,1076,1088`; m:336–341,417–418,446–447 | An end cadence gets a trend fit when constructing the correlation window, then another on the same inputs for extrapolation or fallback. No write to `ts` intervenes. The deterministic polynomial computations are reusable; **the condest calls are not**. |
| `gapfill.c:763–815,818–821` | Every successful final selection refits an order already visited. The `df==0` and bad-condition branches can also refit the previous order immediately before refitting the selected order. All of these deterministic refits can be eliminated. |
| `gapfill.c:771–782,1003–1008` | Intersection size and nearest extrapolation are invariant across polynomial orders. Moreover, the gap filler constructs `steps=lo:hi` with `lo=cw[0]`, `hi=cw[ncw-1]`, so `ncom==ncw` and the nearest-extrapolation branch is never needed there. |
| `octnum.c:428,480–481` | `on_polyconf` computes an economy Q that is discarded. Set `want_q=0`. **Do not reuse the polyfit R:** that QR is pivoted, whereas polyconf's QR is unpivoted. |
| `gapfill.c:1010–1016`; m:343–354 | In the middle-of-transit branch, linear interpolation overwrites every element of the masked residual vector. Skip constructing that vector. Keep `trcw`, which is subsequently used. |
| `gapfill.c:1024–1027`; `octnum.c:775–784` | Only Burg's energy sequence is consumed. Neither the reflection coefficients nor the AR coefficient recursion affects `E`. The last forward/backward error update is discarded too. |
| `gapfill.c:1050–1069`; m:392–413 | With an unchanged correlation window and all AR indices retained, `Ri[a,b]=r[abs(ar[a]-ar[b])]` is independent of `i`. Reuse a successful Cholesky factor, not the solution or RHS. |
| `gapfill.c:971–981,1050–1057` | The first lag pass only needs to establish existence. It can stop at the first retained lag. |
| `gapfill.c:940,1125,1133–1134` | `gapcad` is allocated but never used; `have_cw` and `av` are effectively dead too. |

The measured 906 trend calls are consistent with substantial paired fitting, but the counts alone don't establish exactly how many pairs there are.

### Allocation and zero-fill inventory

`ALLOC` is `calloc`, not `malloc` (`gapfill.c:13`).

| Frequency | Allocation sites | Safe action |
|---|---|---|
| Every Burg call | `octnum.c:759–762`: `ef,eb,t1,t2,ao` | Borrow four existing window scratch arrays; omit `ao` on the energy-only path. |
| Every nonempty lag solve | `gapfill.c:1062–1064`: `Ri,ri` | Grow `Ri` only as necessary; borrow `dd` for `ri`. |
| Every matrix probe | `octnum.c:210–226`: `dg` | Read the original matrix diagonal directly. |
| Every nontriangular solve | `octnum.c:278,290`: `W,ipiv` | Retain successful Cholesky `W` for repeated identical matrices. LU remains unchanged. |
| Every rank solve | `gapfill.c:105–111`: `qty,Rs`; `octnum.c:367–369`: `A,tau,jpvt,R` | Use caller-owned QR storage, including the disposable weighted matrix. |
| Every robustfit | `gapfill.c:127,144–145` | All thirteen allocations are fully written over their subsequently consumed ranges. Neither the initial `b0` nor initial `w` fill is needed. |
| Every robust polynomial chunk | `gapfill.c:223,234,237,251,255` | `tmp,dev,idx,D,ys,Xs` don't need initial zeros. **Keep `coef` at :250 zeroed** for cleanup of unallocated entries. |
| Every trial polynomial order | `octnum.c:412–414,467,473,308` | `xs,d,qty,yf,S->X`, polyconf `xs,A,E`, and mrdivide `At`. Many disappear with trend memoization. |
| Every condest | `gapfill.c:613–615` | `Rt,X,Y,Sold,Z,h,u,ord` do not require initial zeroes on their live ranges. Keep `Ainv,S,idx,idx_hist` zeroed. Particularly, `idx` is read at :659 before the first sort. |
| Every fill invocation, **not** every gap | `gapfill.c:903,930,940,955–957` | Most numerical scratch arrays don't require zeros. Keep the sparse masks zeroed. |
| Every xcorr | `octnum.c:742–743` | Only `[n,M)` needs zeroing. |
| Every spline/filter construction | `octnum.c:550,584–586,655,659–662` | Spline `c` and filter `F` are fully written. Filter `si` must remain zeroed. |

The 8.5% `memset` and 8% allocator self figures are **whole-run** figures. They are not a defensible estimate of the savings from these C changes alone.

## 2. Ranked changes

Estimated savings are **seconds of total stitch time per star**, relative to your already-patched version. These are engineering estimates rather than measurements; inclusive Callgrind percentages are not additive wall-time fractions.

| Rank | Change | Estimated saving | Bit-identity argument |
|---:|---|---:|---|
| 1 | Cache deterministic trend rows across repeated fits; eliminate final refactorization | 0.20–0.45 s | Same input data, order, pivoted QR, confidence calculations and final Horner evaluation. Condest is executed afresh for every original visit. |
| 2 | Caller-owned, destructive robustfit QR; eliminate probe allocation and redundant residual calculation | 0.05–0.18 s | Same `dgeqp3`, `dorgqr`, `on_mtv`, `on_mldivide`, dimensions, workspace sizes and rank test. |
| 3 | Omit unused polyconf Q and unused trial predictions | 0.04–0.12 s | R is extracted before `dorgqr`; predictions are not inputs to confidence calculations. |
| 4 | Energy-only Burg with borrowed scratch | 0.02–0.08 s | Exactly the same `ddot`, `dsyrk`, numerator, denominator and energy recurrence. |
| 5 | Reuse lag-matrix Cholesky, remove redundant window work and zero-fills | 0.005–0.05 s | Reuse only with the same ordered AR set and correlation vector; solve every RHS separately using the same `dpotrs`. |

I'd budget **roughly 0.3–0.8 s/star combined**, not several seconds, pending a new native profile. Rank 3 overlaps with rank 1.

### Robustfit-specific conclusion

There is no unconditional duplicate factorization at `gapfill.c:146,179`. The initial QR is of `X`; the first IRLS QR is of `X .* sqrt(w)`, with `w` already recomputed at :175. The initialization to ones at :164 does not mean the first weighted solve is identical.

A consecutive exact-weight cache is possible, but I'd measure hits before implementing it. The convergence test at :167 generally stops the loop before identical weights recur.

There **is** an unconditional duplicate residual calculation at :159–161 and :170–171 on iteration one. Also, the initial QR's Q is not needed after `Q'*y`; the leverage calculation uses the permuted design and R, not Q. The patch exploits both.

## 3. Unified diff

One combined patch, because the changes share the QR, Burg and solve interfaces. No new dependencies, no build-system changes, and no additional process-global cache.

The trend cache is scoped to a single correlation-window lifetime. It retains each visited order's coefficients, R, normalization, MSE and mean CI. It deliberately does **not** cache the condest result or the selected order.

```diff
diff --git a/src/octnum.h b/src/octnum.h
--- a/src/octnum.h
+++ b/src/octnum.h
@@ -49,6 +49,10 @@
 /* B (n x nrhs) <- A \ B with Octave's dispatch. Returns 0, or -1 on allocation / LAPACK error.
  * *singular (if non-NULL) is set when Octave would warn that the matrix is singular. */
 int on_mldivide(const double *A, int n, double *B, int nrhs, int *singular);
+/* Optional caller-owned Cholesky cache, initially NULL. Free and reset on any
+ * change of A or n. Only successful dpotrf factors are retained. */
+int on_mldivide_cached(const double *A, int n, double *B, int nrhs,
+                       int *singular, double **chol);
 /* E (m x n) = A (m x n) / R (n x n), Octave's mrdivide. */
 int on_mrdivide(const double *A, int m, int n, const double *R, double *E);
 
@@ -60,5 +64,8 @@
 } on_qr_t;
 int on_qr_econ(const double *X, int m, int n, int pivot, int want_q, on_qr_t *out);
 void on_qr_free(on_qr_t *q);
+/* Destructive economy QR. A[m*n], tau[n], R[n*n], optional perm[n].
+ * Non-NULL perm requests pivoting. No ownership transfer. */
+int on_qr_into(double *A, int m, int n, int *perm, int want_q, double *tau, double *R);
 
 /* ---------------------------------------------------------------- polynomials */
@@ -80,5 +87,5 @@
 void on_polyval(const double *p, int nc, const double *x, int n, const double *mu, double *y);
 /* [y, delta] = polyconf(p, x, S, 'mu', mu, 'alpha', 0.05) as our MATLAB stand-in computes it
- * (prediction interval for a new observation). delta may be NULL. */
+ * (prediction interval for a new observation). Either y or delta may be NULL. */
 int on_polyconf(const double *p, const double *x, int n, const on_polyfit_s *S, double *y,
                 double *delta);
@@ -102,5 +109,9 @@
 /* [a, E, k] = autoregressburg_modified(x, p): a has p + 1 entries, E p + 1, k p */
 int on_burg(const double *x, int n, int p, double *a, double *E, double *k);
+/* Four distinct n-element scratch arrays. a and k optional; ao[p+1]
+ * needed only when a is requested. Scratch must not alias x or outputs. */
+int on_burg_work(const double *x, int n, int p, double *a, double *E, double *k,
+                 double *ef, double *eb, double *t1, double *t2, double *ao);
 
 #ifdef __cplusplus
 }
diff --git a/src/octnum.c b/src/octnum.c
--- a/src/octnum.c
+++ b/src/octnum.c
@@ -208,6 +208,4 @@
 static int probe_type(const double *A, int n) {
   int upper = 1, lower = 1, herm = 1;
-  double *dg = malloc((size_t)n * sizeof(double));
-  if (!dg) return MT_FULL;
   for (int j = 0; j < n && upper; j++) {
     double d = A[(size_t)j * n + j];
@@ -215,5 +213,4 @@
     lower = lower && (d != 0);
     herm = herm && (d > 0);
-    dg[j] = d;
   }
   for (int j = 0; j < n && (upper || lower || herm); j++)
@@ -222,7 +219,6 @@
       lower = lower && (aij == 0);
       upper = upper && (aji == 0);
-      herm = herm && (aij == aji && aij * aij < dg[i] * dg[j]);
+      herm = herm && (aij == aji && aij * aij < A[(size_t)i * n + i] * A[(size_t)j * n + j]);
     }
-  free(dg);
   return upper ? MT_UPPER : lower ? MT_LOWER : herm ? MT_HERM : MT_FULL;
 }
@@ -269,6 +265,15 @@
 int on_mldivide(const double *A, int n, double *B, int nrhs, int *singular) {
+  return on_mldivide_cached(A, n, B, nrhs, singular, NULL);
+}
+
+int on_mldivide_cached(const double *A, int n, double *B, int nrhs, int *singular, double **chol) {
   if (singular) *singular = 0;
   if (n <= 0 || nrhs <= 0) return 0;
   if (n == 1) { for (int j = 0; j < nrhs; j++) B[j] = B[j] / A[0]; return 0; }
+  if (chol && *chol) {
+    int info = 0;
+    dpotrs_("L", &n, &nrhs, *chol, &n, B, &n, &info, 1);
+    return info ? -1 : 0;
+  }
   int type = probe_type(A, n), info = 0;
   if (type == MT_UPPER || type == MT_LOWER) {
@@ -283,5 +288,5 @@
     if (info == 0) {
       dpotrs_("L", &n, &nrhs, W, &n, B, &n, &info, 1);
-      free(W);
+      if (chol && !info) *chol = W; else free(W);
       return info ? -1 : 0;
     }
@@ -366,30 +371,38 @@
   out->m = m; out->n = n;
   double *A = malloc((size_t)m * n * sizeof(double)), *tau = malloc((size_t)n * sizeof(double));
-  int *jpvt = pivot ? calloc((size_t)n, sizeof(int)) : NULL;
-  out->R = calloc((size_t)n * n, sizeof(double));
-  int info = 0, lwork, rc = -1;
-  double *work;
+  int *jpvt = pivot ? malloc((size_t)n * sizeof(int)) : NULL;
+  out->R = malloc((size_t)n * n * sizeof(double));
+  int rc = -1;
   if (!A || !tau || !out->R || (pivot && !jpvt)) goto done;
   memcpy(A, X, (size_t)m * n * sizeof(double));
+  if (on_qr_into(A, m, n, jpvt, want_q, tau, out->R)) goto done;
+  if (want_q) { out->Q = A; A = NULL; }
+  if (pivot) { out->perm = jpvt; jpvt = NULL; }
+  rc = 0;
+done:
+  free(A); free(tau); free(jpvt);
+  if (rc) on_qr_free(out);
+  return rc;
+}
+
+int on_qr_into(double *A, int m, int n, int *jpvt, int want_q, double *tau, double *R) {
+  if (m < n || n < 1) return -1;
+  int pivot = jpvt != NULL, info = 0, lwork;
+  double *work;
+  if (pivot) memset(jpvt, 0, (size_t)n * sizeof(int));
+  memset(R, 0, (size_t)n * n * sizeof(double));
   lwork = qr_lwork(pivot ? 1 : 0, m, n, A, jpvt, tau);
-  if (!(work = qr_work_get(lwork))) goto done;
+  if (!(work = qr_work_get(lwork))) return -1;
   if (pivot) dgeqp3_(&m, &n, A, &m, jpvt, tau, work, &lwork, &info);
   else dgeqrf_(&m, &n, A, &m, tau, work, &lwork, &info);
-  if (info) goto done;
-  for (int j = 0; j < n; j++) for (int i = 0; i <= j; i++) out->R[(size_t)j * n + i] = A[(size_t)j * m + i];
+  if (info) return -1;
+  for (int j = 0; j < n; j++) for (int i = 0; i <= j; i++) R[(size_t)j * n + i] = A[(size_t)j * m + i];
   if (want_q) {
     lwork = qr_lwork(2, m, n, A, NULL, tau);
-    if (!(work = qr_work_get(lwork))) goto done;
+    if (!(work = qr_work_get(lwork))) return -1;
     dorgqr_(&m, &n, &n, A, &m, tau, work, &lwork, &info);
-    if (info) goto done;
-    out->Q = A; A = NULL;
-  }
-  if (pivot) {
-    for (int j = 0; j < n; j++) jpvt[j] -= 1;
-    out->perm = jpvt; jpvt = NULL;
+    if (info) return -1;
   }
-  rc = 0;
-done:
-  free(A); free(tau); free(jpvt);
-  if (rc) on_qr_free(out);
-  return rc;
+  if (pivot) for (int j = 0; j < n; j++) jpvt[j] -= 1;
+  return 0;
 }
@@ -469,3 +482,3 @@
   for (int i = 0; i < n; i++) xs[i] = S->use_mu ? (x[i] - S->mu[0]) / S->mu[1] : x[i];
-  on_polyval(p, nc, xs, n, NULL, y);
+  if (y) on_polyval(p, nc, xs, n, NULL, y);
   if (!delta) { free(xs); return 0; }
@@ -479,3 +492,3 @@
     for (int i = 0; i < n; i++) A[(size_t)j * n + i] = xs[i] * A[(size_t)(j + 1) * n + i];
-  if (on_qr_econ(S->X, S->nx, nc, 0, 1, &qr)) goto done;      /* [~, R0] = qr(S.X, 0) */
+  if (on_qr_econ(S->X, S->nx, nc, 0, 0, &qr)) goto done;      /* R0 only; no dorgqr */
   if (on_mrdivide(A, n, nc, qr.R, E)) goto done;               /* E = A / R0 */
@@ -741,3 +754,3 @@
   fftw_complex *sp = c->sp, *z = c->z;
-  memset(in, 0, (size_t)M * sizeof(double));
+  memset(in + n, 0, (size_t)(M - n) * sizeof(double));
   memcpy(in, x, (size_t)n * sizeof(double));
@@ -762,7 +775,15 @@
   if (!ef || !eb || !t1 || !t2 || !ao) { free(ef); free(eb); free(t1); free(t2); free(ao); return -1; }
+  int rc = on_burg_work(x, n, p, a, E, k, ef, eb, t1, t2, ao);
+  free(ef); free(eb); free(t1); free(t2); free(ao);
+  return rc;
+}
+
+int on_burg_work(const double *x, int n, int p, double *a, double *E, double *k,
+                 double *ef, double *eb, double *t1, double *t2, double *ao) {
+  if (n < 1 || p < 0 || p >= n || (a && !ao)) return -1;
   memcpy(ef, x, (size_t)n * sizeof(double));
   memcpy(eb, x, (size_t)n * sizeof(double));
   E[0] = on_dot_same(x, n) / n;                          /* x'*x./N */
-  a[0] = 1.0;
+  if (a) a[0] = 1.0;
   int len = n;
   for (int m = 1; m <= p; m++) {
@@ -774,15 +795,18 @@
     double km = num / den;
-    k[m - 1] = km;
-    for (int i = 0; i < L; i++) t1[i] = efp[i] + km * ebp[i];   /* ef = efp + k*ebp  */
-    for (int i = 0; i < L; i++) t2[i] = ebp[i] + km * efp[i];   /* eb = ebp + k'*efp */
-    { double *u = ef; ef = t1; t1 = u; u = eb; eb = t2; t2 = u; }   /* speed: swap, not copy (same values) */
-    len = L;
-    memcpy(ao, a, (size_t)m * sizeof(double));           /* a = [a;0] + k*[0;flipud(a)] */
-    a[0] = ao[0] + km * 0.0;
-    for (int j = 1; j < m; j++) a[j] = ao[j] + km * ao[m - j];
-    a[m] = 0.0 + km * ao[0];
+    if (k) k[m - 1] = km;
+    if (m < p) {
+      for (int i = 0; i < L; i++) t1[i] = efp[i] + km * ebp[i];
+      for (int i = 0; i < L; i++) t2[i] = ebp[i] + km * efp[i];
+      double *u = ef; ef = t1; t1 = u; u = eb; eb = t2; t2 = u;
+      len = L;
+    }
+    if (a) {
+      memcpy(ao, a, (size_t)m * sizeof(double));
+      a[0] = ao[0] + km * 0.0;
+      for (int j = 1; j < m; j++) a[j] = ao[j] + km * ao[m - j];
+      a[m] = 0.0 + km * ao[0];
+    }
     E[m] = (1 - km * km) * E[m - 1];
   }
-  free(ef); free(eb); free(t1); free(t2); free(ao);
   return 0;
 }
diff --git a/src/gapfill.c b/src/gapfill.c
--- a/src/gapfill.c
+++ b/src/gapfill.c
@@ -11,5 +11,9 @@
 #define EPS DBL_EPSILON
 #define TRY(x) do { if ((x) != 0) { rc = -1; goto done; } } while (0)
 #define ALLOC(p, n) do { (p) = calloc((size_t)((n) > 0 ? (n) : 1), sizeof *(p)); if (!(p)) { rc = -1; goto done; } } while (0)
+#define RAW(p, n) do { \
+  size_t count_ = (size_t)((n) > 0 ? (n) : 1); \
+  if (count_ > (size_t)-1 / sizeof *(p) || !((p) = malloc(count_ * sizeof *(p)))) { rc = -1; goto done; } \
+} while (0)
 
 /* ------------------------------------------------------------------ int vectors / sets */
@@ -96,21 +100,17 @@
 /* b(perm(1:r)) = R(1:r,1:r) \ (Q(:,1:r)' * y) with tol = |R(1)| * maxdim * eps; returns rank */
-static int qr_solve_rank(const double *X, int n, int p, const double *y, double *b, on_qr_t *keep, int maxdim) {
-  on_qr_t qr;
-  if (on_qr_econ(X, n, p, 1, 1, &qr)) return -1;
-  double tol = fabs(qr.R[0]) * maxdim * EPS;
+static int qr_solve_rank(double *X, int n, int p, const double *y, double *b, int maxdim,
+                         double *R, int *perm, double *tau, double *qty) {
+  if (on_qr_into(X, n, p, perm, 1, tau, R)) return -1;
+  double tol = fabs(R[0]) * maxdim * EPS;
   int r = 0;
-  for (int j = 0; j < p; j++) if (fabs(qr.R[(size_t)j * p + j]) > tol) r++;
+  for (int j = 0; j < p; j++) if (fabs(R[(size_t)j * p + j]) > tol) r++;
   for (int j = 0; j < p; j++) b[j] = 0.0;
   if (r > 0) {
-    double *qty = malloc((size_t)r * sizeof(double)), *Rs = malloc((size_t)r * r * sizeof(double));
-    if (!qty || !Rs) { free(qty); free(Rs); on_qr_free(&qr); return -1; }
-    on_mtv(qr.Q, n, r, y, qty);
-    for (int j = 0; j < r; j++) for (int i = 0; i < r; i++) Rs[(size_t)j * r + i] = qr.R[(size_t)j * p + i];
-    int e = on_mldivide(Rs, r, qty, 1, NULL);
-    for (int j = 0; j < r && !e; j++) b[qr.perm[j]] = qty[j];
-    free(qty); free(Rs);
-    if (e) { on_qr_free(&qr); return -1; }
+    on_mtv(X, n, r, y, qty);
+    if (r < p)
+      for (int j = 1; j < r; j++) memmove(R + (size_t)j * r, R + (size_t)j * p, (size_t)r * sizeof(double));
+    if (on_mldivide(R, r, qty, 1, NULL)) return -1;
+    for (int j = 0; j < r; j++) b[perm[j]] = qty[j];
   }
-  if (keep) *keep = qr; else on_qr_free(&qr);
   return r;
 }
@@ -121,8 +121,7 @@
   const double tune = 4.685, D = sqrt(EPS);
   int rc = 0, p = k + 1, n = 0;
-  double *X = NULL, *y = NULL, *E = NULL, *h = NULL, *adj = NULL, *r = NULL, *w = NULL, *b0 = NULL;
-  double *xw = NULL, *yw = NULL, *work = NULL, *Xp = NULL, *Rs = NULL;
-  on_qr_t qr;
-  memset(&qr, 0, sizeof qr);
-  ALLOC(X, (size_t)n0 * p); ALLOC(y, n0);
+  double *X = NULL, *y = NULL, *h = NULL, *adj = NULL, *r = NULL, *w = NULL, *b0 = NULL;
+  double *xw = NULL, *yw = NULL, *work = NULL, *Rs = NULL;
+  int *perm = NULL;
+  RAW(X, (size_t)n0 * p); RAW(y, n0);
   for (int i = 0; i < n0; i++) {
@@ -143,13 +142,15 @@
   if (n <= p) { rc = -2; goto done; }                 /* stats:robustfit:NotEnoughData */
-  ALLOC(E, (size_t)n * p); ALLOC(h, n); ALLOC(adj, n); ALLOC(r, n); ALLOC(w, n); ALLOC(b0, p);
-  ALLOC(xw, (size_t)n * p); ALLOC(yw, n); ALLOC(work, n); ALLOC(Xp, (size_t)n * p); ALLOC(Rs, (size_t)p * p);
-  int xrank = qr_solve_rank(X, n, p, y, b, &qr, n > p ? n : p);
+  RAW(h, n); RAW(adj, n); RAW(r, n); RAW(w, n); RAW(b0, p);
+  RAW(xw, (size_t)n * p); RAW(yw, n); RAW(work, n);
+  RAW(Rs, (size_t)p * p); RAW(perm, p);
+  memcpy(xw, X, (size_t)n * p * sizeof(double));
+  int xrank = qr_solve_rank(xw, n, p, y, b, n > p ? n : p, Rs, perm, work, r);
   if (xrank <= 0) { rc = -3; goto done; }             /* rank zero or failure */
   /* E = X(:, perm(1:xrank)) / R(1:xrank, 1:xrank);  h = min(.9999, sum(E.*E, 2)) */
-  for (int j = 0; j < xrank; j++) memcpy(Xp + (size_t)j * n, X + (size_t)qr.perm[j] * n, (size_t)n * sizeof(double));
-  for (int j = 0; j < xrank; j++) for (int i = 0; i < xrank; i++) Rs[(size_t)j * xrank + i] = qr.R[(size_t)j * p + i];
-  TRY(on_mrdivide(Xp, n, xrank, Rs, E));
+  for (int j = 0; j < xrank; j++) memcpy(xw + (size_t)j * n, X + (size_t)perm[j] * n, (size_t)n * sizeof(double));
+  /* mrdivide copies A to At before writing E; its scalar path is elementwise. */
+  TRY(on_mrdivide(xw, n, xrank, Rs, xw));
   for (int i = 0; i < n; i++) {
     double s = 0.0;
-    for (int j = 0; j < xrank; j++) { double e = E[(size_t)j * n + i]; s += e * e; }
+    for (int j = 0; j < xrank; j++) { double e = xw[(size_t)j * n + i]; s += e * e; }
     h[i] = s < 0.9999 ? s : 0.9999;                    /* min(0.9999, s), NaN ignored */
@@ -161,12 +162,14 @@
   double ols_s = on_norm2(r, n) / sqrt((double)dfe);
   int iter = 0, wxrank = xrank;
-  for (int j = 0; j < p; j++) b0[j] = 0.0;
-  for (int i = 0; i < n; i++) w[i] = 1.0;
   for (;;) {
     int go = iter == 0;
     if (!go) for (int j = 0; j < p && !go; j++) go = fabs(b[j] - b0[j]) > D * max_nan(fabs(b[j]), fabs(b0[j]));
     if (!go || iter >= 50) break;
     iter++;
-    on_mv(X, n, p, b, r);
-    for (int i = 0; i < n; i++) r[i] = (y[i] - r[i]) * adj[i];       /* radj = r .* adjfactor */
+    if (iter == 1) {
+      for (int i = 0; i < n; i++) r[i] = r[i] * adj[i];
+    } else {
+      on_mv(X, n, p, b, r);
+      for (int i = 0; i < n; i++) r[i] = (y[i] - r[i]) * adj[i];
+    }
     double s = madsigma(r, n, wxrank, work);
@@ -178,3 +181,3 @@
     for (int i = 0; i < n; i++) { double sw = sqrt(w[i]); yw[i] = y[i] * sw; for (int j = 0; j < p; j++) xw[(size_t)j * n + i] = X[(size_t)j * n + i] * sw; }
-    wxrank = qr_solve_rank(xw, n, p, yw, b, NULL, n > p ? n : p);
+    wxrank = qr_solve_rank(xw, n, p, yw, b, n > p ? n : p, Rs, perm, work, r);
     if (wxrank < 0) { rc = -1; goto done; }
@@ -203,6 +206,5 @@
 done:
-  free(X); free(y); free(E); free(h); free(adj); free(r); free(w); free(b0); free(xw); free(yw); free(work);
-  free(Xp); free(Rs);
-  on_qr_free(&qr);
+  free(X); free(y); free(h); free(adj); free(r); free(w); free(b0); free(xw); free(yw); free(work);
+  free(perm); free(Rs);
   return rc;
 }
@@ -736,94 +738,107 @@
 
-typedef struct { double p[64]; int nc; double mu[2
