The saving is real. The current `on_polyconf` optimization removes the unused Q, but repeated fits still perform both QR factorizations and the prediction-interval calculation.

- **Per-order cache:** retain coefficients, `mu`, trend samples, pivoted R, AIC and mean CI. Their inputs and arithmetic are identical on repeated visits (`gapfill.c:743–798`; `octnum.c:402–439,460–491`). In particular, `on_polyconf` computes the trend *before* testing `delta` (`octnum.c:465–467`), so the cached trend is bit-identical to the final `delta=NULL` evaluation.
- **Selection and RNG:** rollback, final selection and NaN fallback always reference visited orders (`gapfill.c:768–772,798–829`). Replay the selection loop and every original `gf_condest_upper` call, using the cached R. Never cache condition estimates. If a different estimate permits additional orders, compute those lazily.
- **Cache lifetime:** one cadence only. The calls at `gapfill.c:1012,1080,1092` have unchanged inputs until the write at `1107–1108`. The window construction at `1001–1008` proves `ncom == ncw`. Standalone calls retain the general intersection and nearest-extrapolation logic, computed once.

This removes at least **906 final refactorizations** if all 906 calls succeed, plus rollback/fallback refits and repeated-window work. No numerical primitives or BLAS/LAPACK shapes change. I haven't compiled or run the bytewise checks here; the timing estimate remains unverified.

```diff
--- a/src/gapfill.c
+++ b/src/gapfill.c
@@ -738,99 +738,139 @@
 
 /* ------------------------------------------------------------------ fit_trend */
 
-typedef struct { double p[64]; int nc; double mu[2]; } poly_t;
-
-static int fit_poly(const double *x, const double *y, int nx, int order, const double *steps, int ns, poly_t *P,
-                    on_polyfit_s *S, double *trend, double *delta) {
-  if (order + 1 > 64) return -1;
-  if (on_polyfit(x, y, nx, order, 1, P->p, S)) return -1;
-  P->nc = order + 1; P->mu[0] = S->mu[0]; P->mu[1] = S->mu[1];
-  return on_polyconf(P->p, steps, ns, S, trend, delta);
+enum { TREND_ORDERS = 64 };
+
+typedef struct {
+  double p[TREND_ORDERS], mu[2];
+  double *trend, *R, mci;
+  int nc, df, stop;
+} trend_row;
+
+/* One immutable input window. Only orders [0, nrows) have been visited. */
+typedef struct {
+  double *x, *y, *steps, *delta, *nearest;
+  trend_row *rows;
+  int nrows;
+  double aic[TREND_ORDERS];
+} trend_cache;
+
+static void trend_clear(trend_cache *c) {
+  if (!c->rows) return;
+  for (int j = 0; j < c->nrows; j++) {
+    free(c->rows[j].trend);
+    free(c->rows[j].R);
+  }
+  free(c->rows);
+  free(c->x); free(c->y); free(c->steps); free(c->delta); free(c->nearest);
+  *c = (trend_cache){0};
+}
+
+/* Append just the next order; count even a partial row for error cleanup. */
+static int trend_append(trend_cache *c, int navail, int nsteps, int ncom) {
+  int rc = 0, order = c->nrows++;
+  trend_row *row = &c->rows[order];
+  on_polyfit_s S = {0};
+  ALLOC(row->trend, nsteps);
+  TRY(on_polyfit(c->x, c->y, navail, order, 1, row->p, &S));
+  row->nc = S.nc; row->df = S.df;
+  memcpy(row->mu, S.mu, sizeof row->mu);
+  TRY(on_polyconf(row->p, c->steps, nsteps, &S, row->trend, c->delta));
+  if (!S.df) goto done;
+
+  int K = row->nc;
+  double n = ncom, mse = pow(S.normr, 2.0) / n;
+  if (c->nearest) {
+    double s = 0.0;
+    for (int k = 0; k < nsteps; k++) { double d = c->nearest[k] - row->trend[k]; s += sq_el(d, nsteps); }
+    mse = s / nsteps;
+  }
+  if (K != ncom - 1) {
+    if (mse > 0) {
+      if (log(mse) >= 0) c->aic[order] = 2 * K + n * log(mse) + 2 * K * (K + 1) / (n - K - 1);
+      else c->aic[order] = log(n * mse) + 2 * K * (K + 1) / (n - K - 1);
+    } else {
+      c->aic[order] = INFINITY;
+      row->stop = 1;  /* break before condest, unlike K == ncom - 1 */
+      goto done;
+    }
+  } else c->aic[order] = INFINITY;
+  row->R = S.R;       /* pivoted R from polyfit, not polyconf's R0 */
+  S.R = NULL;
+done:
+  on_polyfit_free(&S);
+  return rc;
+}
+
+/* All visits before trend_clear must have identical inputs (except rng and outputs). */
+static int fit_trend_cached(trend_cache *c, int ncom, const int *steps_i, int nsteps, const int *avail, int navail,
+                            const double *ts, double maxOrderIn, gf_rng *rng, double *trend, int *order_out,
+                            double *pcoef, double *mu) {
+  int rc = 0;
+  if (navail < 1 || nsteps < 0) return -1;
+  int maxOrder = (int)(maxOrderIn < navail - 1 ? maxOrderIn : navail - 1);
+  if (!c->rows) {
+    int cap = maxOrder >= TREND_ORDERS ? TREND_ORDERS : (maxOrder > 0 ? maxOrder + 1 : 1);
+    ALLOC(c->rows, cap);
+    ALLOC(c->x, navail); ALLOC(c->y, navail);
+    ALLOC(c->steps, nsteps); ALLOC(c->delta, nsteps);
+    for (int k = 0; k < navail; k++) { c->x[k] = avail[k]; c->y[k] = ts[avail[k] - 1]; }
+    for (int k = 0; k < nsteps; k++) c->steps[k] = steps_i[k];
+    if (navail > 1 && nsteps > 0 &&
+        (avail[navail - 1] < steps_i[nsteps - 1] || avail[0] > steps_i[0])) {
+      ALLOC(c->nearest, nsteps);
+      on_interp1_nearest_extrap(c->x, c->y, navail, c->steps, nsteps, c->nearest);
+    }
+  }
+
+  int order = 0;
+  double prevCI = 1e9;
+  for (;;) {
+    if (order >= TREND_ORDERS) return -1;  /* old fit_poly limit, only if reached */
+    int fresh = order == c->nrows;
+    if (fresh) TRY(trend_append(c, navail, nsteps, ncom));
+    trend_row *row = &c->rows[order];
+    if (row->df == 0) {
+      if (order > 0) order--;
+      break;
+    }
+    if (row->stop) break;
+    /* Replay condest even on hits. A different result can expose new orders. */
+    int cerr = 0;
+    double ce = gf_condest_upper(row->R, row->nc, rng, &cerr);
+    if (cerr) { rc = -1; goto done; }
+    if (fresh) row->mci = on_mean(c->delta, nsteps);
+    if (ce > 1e6) {
+      if (--order < 0) return -4;
+      break;
+    }
+    if (order >= maxOrder || row->mci > prevCI) break;
+    prevCI = row->mci;
+    order++;
+  }
+  int fitted = order > 0 ? argmin_first(c->aic, order + 1) : 0;
+  const trend_row *selected = &c->rows[fitted];
+  for (int k = 0; k < nsteps; k++) {
+    if (isnan(selected->trend[k])) { fitted = 0; selected = &c->rows[0]; break; }
+  }
+  if (nsteps) memcpy(trend, selected->trend, (size_t)nsteps * sizeof(double));
+  *order_out = fitted;
+  if (pcoef) memcpy(pcoef, selected->p, (size_t)selected->nc * sizeof(double));
+  if (mu) memcpy(mu, selected->mu, sizeof selected->mu);
+done:
+  return rc;
 }
 
 int gf_fit_trend(const int *steps_i, int nsteps, const int *avail, int navail, const double *ts, double maxOrderIn,
                  gf_rng *rng, double *trend, int *order_out, double *pcoef, double *mu) {
-  int rc = 0;
-  double *x = NULL, *y = NULL, *steps = NULL, *delta = NULL, *aic = NULL, *tmp = NULL;
-  on_polyfit_s S;
-  poly_t P;
-  memset(&S, 0, sizeof S);
-  int maxOrder = (int)(maxOrderIn < navail - 1 ? maxOrderIn : navail - 1);
-  ALLOC(x, navail); ALLOC(y, navail); ALLOC(steps, nsteps); ALLOC(delta, nsteps); ALLOC(aic, maxOrder + 1);
-  ALLOC(tmp, nsteps);
-  for (int k = 0; k < navail; k++) { x[k] = avail[k]; y[k] = ts[avail[k] - 1]; }
-  for (int k = 0; k < nsteps; k++) steps[k] = steps_i[k];
-  int bad = 0, order = 0;
-  double prevCI = 1e9;
-  for (;;) {
-    on_polyfit_free(&S);
-    TRY(fit_poly(x, y, navail, order, steps, nsteps, &P, &S, trend, delta));
-    if (S.df == 0) {
-      order = order - 1 > 0 ? order - 1 : 0;
-      on_polyfit_free(&S);
-      TRY(fit_poly(x, y, navail, order, steps, nsteps, &P, &S, trend, NULL));
-      break;
-    }
-    int K = P.nc;
-    /* n = length(intersect(nTimeSteps, indexOfAvailable)) */
-    int ncom = 0;
-    for (int a = 0, b = 0; a < nsteps && b < navail;) {
-      if (steps_i[a] == avail[b]) { ncom++; a++; b++; } else if (steps_i[a] < avail[b]) a++; else b++;
-    }
-    double n = ncom, mse = pow(S.normr, 2.0) / n;
-    if (avail[navail - 1] < steps_i[nsteps - 1] || avail[0] > steps_i[0]) {
-      on_interp1_nearest_extrap(x, y, navail, steps, nsteps, tmp);
-      double s = 0.0;
-      for (int k = 0; k < nsteps; k++) { double d = tmp[k] - trend[k]; s += sq_el(d, nsteps); }
-      mse = s / nsteps;
-    }
-    if (K != ncom - 1) {
-      if (mse > 0) {
-        if (log(mse) >= 0) aic[order] = 2 * K + n * log(mse) + 2 * K * (K + 1) / (n - K - 1);
-        else aic[order] = log(n * mse) + 2 * K * (K + 1) / (n - K - 1);
-      } else { aic[order] = INFINITY; break; }
-    } else aic[order] = INFINITY;
-    int cerr = 0;
-    double ce = gf_condest_upper(S.R, S.nc, rng, &cerr);
-    if (cerr) { rc = -1; goto done; }
-    if (ce > 1e6) bad = 1;
-    double mci = on_mean(delta, nsteps);
-    if (order >= maxOrder || bad || mci > prevCI) {
-      if (bad) {
-        order = order - 1;
-        if (order < 0) { rc = -4; goto done; }
-        on_polyfit_free(&S);
-        TRY(fit_poly(x, y, navail, order, steps, nsteps, &P, &S, trend, NULL));
-      }
-      break;
-    }
-    order = order + 1;
-    prevCI = mci;
-  }
-  int fitted = order;
-  if (order > 0) {
-    int m = argmin_first(aic, order + 1);
-    if (m < fitted) fitted = m;
-    on_polyfit_free(&S);
-    TRY(fit_poly(x, y, navail, fitted, steps, nsteps, &P, &S, trend, NULL));
-  } else if (order == 0) {
-    on_polyfit_free(&S);
-    TRY(fit_poly(x, y, navail, fitted, steps, nsteps, &P, &S, trend, NULL));
-  }
-  int anynan = 0;
-  for (int k = 0; k < nsteps; k++) anynan = anynan || isnan(trend[k]);
-  if (anynan) {
-    fitted = 0;
-    on_polyfit_free(&S);
-    TRY(fit_poly(x, y, navail, 0, steps, nsteps, &P, &S, trend, NULL));
-  }
-  *order_out = fitted;
-  if (pcoef) memcpy(pcoef, P.p, (size_t)P.nc * sizeof(double));
-  if (mu) { mu[0] = P.mu[0]; mu[1] = P.mu[1]; }
-done:
-  on_polyfit_free(&S);
-  free(x); free(y); free(steps); free(delta); free(aic); free(tmp);
+  trend_cache c = {0};
+  int ncom = 0;
+  for (int a = 0, b = 0; a < nsteps && b < navail;) {
+    if (steps_i[a] == avail[b]) { ncom++; a++; b++; } else if (steps_i[a] < avail[b]) a++; else b++;
+  }
+  int rc = fit_trend_cached(&c, ncom, steps_i, nsteps, avail, navail, ts, maxOrderIn, rng,
+                            trend, order_out, pcoef, mu);
+  trend_clear(&c);
   return rc;
 }
 
 /* ------------------------------------------------------------------ fill_short_gaps */
@@ -901,6 +941,7 @@
   int *gapcad = NULL, *gst = NULL, *gen = NULL, *cw = NULL, *ar = NULL, *lags = NULL, *keep = NULL, *steps = NULL;
   int ncw = 0, nar = 0, lo = 0, hi = 0, len = 0, nfpe = 0, have_cw = 0;
   gf_ivec av = {0};
+  trend_cache tc = {0};
   memcpy(ts, ts_in, (size_t)n * sizeof(double));
   *trend_valid = 0;
   if (unc_in) memcpy(unc, unc_in, (size_t)n * sizeof(double));
@@ -1009,7 +1050,9 @@
         if (isEnd[i - 1]) {
           int ord;
           double pc[64], mu2[2];
-          TRY(gf_fit_trend(steps, len, cw, ncw, ts, p->maxDetrendPolyOrder, rng, trcw, &ord, pc, mu2));
+          /* cw is sorted and contained in steps = lo:hi, so ncom == ncw. */
+          TRY(fit_trend_cached(&tc, ncw, steps, len, cw, ncw, ts, p->maxDetrendPolyOrder,
+                               rng, trcw, &ord, pc, mu2));
         } else memcpy(trcw, trend + lo - 1, (size_t)len * sizeof(double));
         memset(cwmask + lo - 1, 0, (size_t)len);
         for (int k = 0; k < ncw; k++) cwmask[cw[k] - 1] = 1;
@@ -1077,7 +1120,8 @@
       if (useFallback) {
         int ord;
         double pc[64], mu2[2];
-        TRY(gf_fit_trend(steps, len, cw, ncw, ts, p->maxDetrendPolyOrder, rng, trcw, &ord, pc, mu2));
+        TRY(fit_trend_cached(&tc, ncw, steps, len, cw, ncw, ts, p->maxDetrendPolyOrder,
+                             rng, trcw, &ord, pc, mu2));
         if (unc) { for (int k = 0; k < nk; k++) fpe[k] = sq_el(unc[ar[keep[k]] - 1], nk); nfpe = nk; }
         else { for (int k = 0; k < nk; k++) fpe[k] = 0; nfpe = nk; }
         on_polyval(pc, ord + 1, &(double){(double)i}, 1, mu2, &trendValue);
@@ -1089,12 +1133,14 @@
         else {
           int ord;
           double pc[64], mu2[2];
-          TRY(gf_fit_trend(steps, len, cw, ncw, ts, p->maxDetrendPolyOrder, rng, trcw, &ord, pc, mu2));
+          TRY(fit_trend_cached(&tc, ncw, steps, len, cw, ncw, ts, p->maxDetrendPolyOrder,
+                               rng, trcw, &ord, pc, mu2));
           on_polyval(pc, ord + 1, &(double){(double)i}, 1, mu2, &trendValue);
         }
         for (int k = 0; k < nk; k++) aar[k] = ts[ar[keep[k]] - 1] - trcw[ar[keep[k]] - lo];
         on_mtv(avec, nk, 1, aar, &fitValue);            /* a' * (...) */
       }
+      trend_clear(&tc);  /* never reuse across a cadence write or window change */
       if (unc) {
         double s2 = 0.0;
         for (int k = 0; k < nk; k++) s2 += sq_el(unc[ar[keep[k]] - 1], nk);
@@ -1131,6 +1177,7 @@
   for (int i = 0; i < n; i++) if (upward[i]) astro[i] = 1;
   TRY(mask_to_iv(astro, n, astro_out));
 done:
+  trend_clear(&tc);
   free(avail); free(astro); free(upward); free(isEnd); free(zm); free(cwmask);
   free(tsac); free(work); free(trcw); free(tscw); free(r); free(fpe); free(Ri); free(ri);
   free(xa); free(ya); free(stp); free(dd); free(aar);
```

No changes to `octnum.c`, `octnum.h`, or the public `gf_fit_trend` signature are needed. Keep the existing strict floating-point build flags, including `-ffp-contract=off`.
