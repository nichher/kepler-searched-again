/* spsd.h: port of the cadence-identification half of NASA TPS's detect_pixel_sensitivity_dropouts.m
 * (source-code/matlab/tps/search/mfiles/@tpsClass/, DR25 / SOC 9.3), header-only so that every build of
 * tools/kr_search.cu (nvcc and g++, many scripts) picks it up without new objects or libraries.
 *
 * kr_search already computes NASA's dropout (+) and flare (-) step statistics and the transit statistic
 * for every trial duration. NASA then (per cadence i, over the trial durations k):
 *   dropoutDetection(i) = any_k drop(i,k) > pixelSensitivityDropoutThreshold & all_k drop(i,k) > transit(i,k)
 *   transitDetection(i) = any_k transit(i,k) > searchTransitThreshold & any_k transit(i,k) > drop(i,k)
 *   (flares the same with the flare statistic), vetoes dropout clusters that touch a transit cluster
 *   (veto_transit_leading_trailing_clusters), widens each cluster to the flux excursion around it
 *   (identify_cadences_contaminated_by_dropout: medfilt1 trend, MATLAB zero padding), drops clusters with
 *   no step in the flux (remove_false_detections: medians and bisquare robust line fits 3..28 cadences each
 *   side of the cluster's peak, located by locate_center_of_asymmetric_peak), and returns the union of the
 *   dropout and flare cadences. compute_multiple_event_statistic adds those cadences to the de-emphasised
 *   ones (initialize_deemphasis_weights, with the gaps, fills and outliers) before the fold.
 *
 * Usage: spsd_acc_init; per duration spsd_acc_add (statistics per cadence, NaN -> 0 done inside, as NASA);
 * spsd_cadences -> 0/1 per cadence. Quirks of the NASA code kept on purpose: flares are widened with the
 * dropout routine (largest flux drop in the cluster), and remove_false_detections uses the maximum of the
 * DROPOUT statistic for flare clusters too. Numerics: robustfit follows tests/octave/shims/robustfit.m
 * (the stand-in the project validated against Octave); QR is a small Householder QR (column-pivoted for
 * robustfit, unpivoted for polyfit, as Octave), so
 * results can differ from LAPACK in the last bits; only an argmax and a threshold comparison depend on them.
 */
#ifndef SPSD_H
#define SPSD_H
#include <math.h>
#include <float.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

typedef struct {
  long n;
  double thr, tthr;              /* pixelSensitivityDropoutThreshold, searchTransitThreshold */
  unsigned char *d_any, *d_all, *f_any, *f_all, *t_thr, *t_gt_d, *t_gt_f;
  double *maxdrop;               /* max over durations of the dropout statistic (NaN -> 0) */
  int nk;
} spsd_acc;

static int spsd_acc_init(spsd_acc *a, long n, double thr, double tthr) {
  memset(a, 0, sizeof *a);
  a->n = n; a->thr = thr; a->tthr = tthr;
  size_t b = (size_t)(n > 0 ? n : 1);
  a->d_any = (unsigned char *)calloc(b, 1); a->d_all = (unsigned char *)malloc(b);
  a->f_any = (unsigned char *)calloc(b, 1); a->f_all = (unsigned char *)malloc(b);
  a->t_thr = (unsigned char *)calloc(b, 1); a->t_gt_d = (unsigned char *)calloc(b, 1);
  a->t_gt_f = (unsigned char *)calloc(b, 1); a->maxdrop = (double *)calloc(b, sizeof(double));
  if (!a->d_any || !a->d_all || !a->f_any || !a->f_all || !a->t_thr || !a->t_gt_d || !a->t_gt_f || !a->maxdrop) return -1;
  memset(a->d_all, 1, b); memset(a->f_all, 1, b);
  return 0;
}
static void spsd_acc_free(spsd_acc *a) {
  free(a->d_any); free(a->d_all); free(a->f_any); free(a->f_all); free(a->t_thr); free(a->t_gt_d); free(a->t_gt_f);
  free(a->maxdrop); memset(a, 0, sizeof *a);
}
/* MATLAB max over a row ignoring NaN (NaN only if all are NaN), then NaN -> 0 */
static double spsd_nanmax3(double a, double b, double c) {
  double m = NAN;
  if (!isnan(a)) m = a;
  if (!isnan(b) && (isnan(m) || b > m)) m = b;
  if (!isnan(c) && (isnan(m) || c > m)) m = c;
  return isnan(m) ? 0.0 : m;
}
/* One trial duration: drop[i], flare[i] = max over the 3 sub-cadence phases of corr/norm (already NaN -> 0
 * by the caller with spsd_nanmax3), trans[i] likewise from the hi-res transit correlation/normalization. */
static void spsd_acc_add(spsd_acc *a, const double *drop, const double *flare, const double *trans) {
  for (long i = 0; i < a->n; i++) {
    double d = drop[i], f = flare[i], t = trans[i];
    if (d > a->thr) a->d_any[i] = 1;
    if (!(d > t)) a->d_all[i] = 0;
    if (f > a->thr) a->f_any[i] = 1;
    if (!(f > t)) a->f_all[i] = 0;
    if (t > a->tthr) a->t_thr[i] = 1;
    if (t > d) a->t_gt_d[i] = 1;
    if (t > f) a->t_gt_f[i] = 1;
    if (a->nk == 0 || d > a->maxdrop[i]) a->maxdrop[i] = d;
  }
  a->nk++;
}

/* ------------------------------------------------------------------ small numerics */
static int spsd_cmp_d(const void *x, const void *y) {
  double a = *(const double *)x, b = *(const double *)y;
  return a < b ? -1 : a > b ? 1 : 0;
}
static double spsd_median(const double *x, long n, double *tmp) {   /* no NaN in our inputs */
  if (n <= 0) return NAN;
  memcpy(tmp, x, (size_t)n * sizeof(double));
  qsort(tmp, (size_t)n, sizeof(double), spsd_cmp_d);
  return n % 2 ? tmp[n / 2] : (tmp[n / 2 - 1] + tmp[n / 2]) / 2;
}
static double spsd_mad1(const double *x, long n, double *tmp) {     /* mad(x, 1) */
  double m = spsd_median(x, n, tmp);
  double *d = tmp + n;
  for (long i = 0; i < n; i++) d[i] = fabs(x[i] - m);
  return spsd_median(d, n, tmp);
}
/* Column-pivoted Householder QR of X (m x p, column-major, overwritten), as qr(X, 0) with permutation:
 * R in the upper triangle, Householder vectors below, tau, perm (0-based). Column norms recomputed. */
static void spsd_qrp(double *X, int m, int p, double *tau, int *perm, int pivot) {
  for (int j = 0; j < p; j++) perm[j] = j;
  int kmax = m < p ? m : p;
  for (int k = 0; k < kmax; k++) {
    int best = k; double bn = -1;
    for (int j = k; j < p && pivot; j++) {
      double s = 0; for (int i = k; i < m; i++) s += X[(size_t)j * m + i] * X[(size_t)j * m + i];
      if (s > bn) { bn = s; best = j; }
    }
    if (best != k) {
      for (int i = 0; i < m; i++) { double t = X[(size_t)k * m + i]; X[(size_t)k * m + i] = X[(size_t)best * m + i]; X[(size_t)best * m + i] = t; }
      int t = perm[k]; perm[k] = perm[best]; perm[best] = t;
    }
    double *v = X + (size_t)k * m;
    double nrm = 0; for (int i = k; i < m; i++) nrm += v[i] * v[i];
    nrm = sqrt(nrm);
    if (nrm == 0) { tau[k] = 0; continue; }
    double alpha = v[k] >= 0 ? -nrm : nrm;
    double v0 = v[k] - alpha;
    for (int i = k + 1; i < m; i++) v[i] /= v0;
    tau[k] = -v0 / alpha;                    /* H = I - tau u u', u = [1; v(k+1:m)] */
    v[k] = alpha;
    for (int j = k + 1; j < p; j++) {
      double *c = X + (size_t)j * m;
      double s = c[k]; for (int i = k + 1; i < m; i++) s += v[i] * c[i];
      s *= tau[k];
      c[k] -= s; for (int i = k + 1; i < m; i++) c[i] -= s * v[i];
    }
  }
}
/* y <- Q' y with the reflectors left by spsd_qrp */
static void spsd_qty(const double *X, int m, int p, const double *tau, double *y) {
  int kmax = m < p ? m : p;
  for (int k = 0; k < kmax; k++) {
    if (tau[k] == 0) continue;
    const double *v = X + (size_t)k * m;
    double s = y[k]; for (int i = k + 1; i < m; i++) s += v[i] * y[i];
    s *= tau[k];
    y[k] -= s; for (int i = k + 1; i < m; i++) y[i] -= s * v[i];
  }
}
/* least squares with rank truncation as the robustfit stand-in: b(perm(1:r)) = R(1:r,1:r) \ (Q'y)(1:r).
 * A (m x p) is copied. Returns the rank r; Rdiag optional out (|R(1,1)| for the tolerance). work: m*p + 2m + 2p. */
static int spsd_lsq_p(const double *A, int m, int p, const double *y, double *b, double *work, int *iwork,
                      double *Rkeep, int pivot) {
  double *X = work, *tau = X + (size_t)m * p, *qy = tau + p;
  memcpy(X, A, (size_t)m * p * sizeof(double));
  memcpy(qy, y, (size_t)m * sizeof(double));
  spsd_qrp(X, m, p, tau, iwork, pivot);
  spsd_qty(X, m, p, tau, qy);
  double tol = fabs(X[0]) * (m > p ? m : p) * DBL_EPSILON;
  int r = 0, kmax = m < p ? m : p;
  for (int k = 0; k < kmax; k++) if (fabs(X[(size_t)k * m + k]) > tol) r++;
  for (int j = 0; j < p; j++) b[j] = 0;
  double *z = qy + m;   /* p scratch */
  for (int k = r - 1; k >= 0; k--) {
    double s = qy[k];
    for (int j = k + 1; j < r; j++) s -= X[(size_t)j * m + k] * z[j];
    z[k] = s / X[(size_t)k * m + k];
  }
  for (int k = 0; k < r; k++) b[iwork[k]] = z[k];
  if (Rkeep) {   /* R(1:r,1:r) column-major r x r and perm in iwork */
    for (int j = 0; j < r; j++) for (int i = 0; i < r; i++) Rkeep[(size_t)j * r + i] = i <= j ? X[(size_t)j * m + i] : 0;
  }
  return r;
}
static int spsd_lsq(const double *A, int m, int p, const double *y, double *b, double *work, int *iwork,
                    double *Rkeep) { return spsd_lsq_p(A, m, p, y, b, work, iwork, Rkeep, 1); }
static double spsd_bisq(double u) { return fabs(u) < 1 ? (1 - u * u) * (1 - u * u) : 0; }
static double spsd_madsigma(const double *r, int n, int p, double *tmp) {
  for (int i = 0; i < n; i++) tmp[i] = fabs(r[i]);
  qsort(tmp, (size_t)n, sizeof(double), spsd_cmp_d);
  int s0 = (p > 1 ? p : 1) - 1;
  return spsd_median(tmp + s0, n - s0, tmp + n) / 0.6745;
}
/* [b, stats] = robustfit(Xr, y) (bisquare, constant on) as tests/octave/shims/robustfit.m.
 * Xr: n x k (column-major), b: k + 1. want_s: also stats.s. Returns 0, or -1 (not enough data / rank 0). */
static int spsd_robustfit(const double *Xr, int n, int k, const double *y, double *b, double *s_out) {
  int p = k + 1, rc = 0;
  if (n <= p) return -1;
  double *X = (double *)malloc((size_t)n * p * sizeof(double));
  double *work = (double *)malloc(((size_t)n * p + 2 * (size_t)n + 4 * (size_t)p + 8) * sizeof(double));
  double *R = (double *)malloc((size_t)p * p * sizeof(double)), *E = (double *)malloc((size_t)n * p * sizeof(double));
  double *h = (double *)malloc((size_t)n * sizeof(double)), *adj = (double *)malloc((size_t)n * sizeof(double));
  double *r = (double *)malloc((size_t)n * sizeof(double)), *w = (double *)malloc((size_t)n * sizeof(double));
  double *b0 = (double *)malloc((size_t)p * sizeof(double)), *tmp = (double *)malloc(4 * (size_t)n * sizeof(double) + 8);
  double *Xw = (double *)malloc((size_t)n * p * sizeof(double)), *yw = (double *)malloc((size_t)n * sizeof(double));
  int *perm = (int *)malloc((size_t)p * sizeof(int)), *perm2 = (int *)malloc((size_t)p * sizeof(int));
  if (!X || !work || !R || !E || !h || !adj || !r || !w || !b0 || !tmp || !Xw || !yw || !perm || !perm2) { rc = -1; goto done; }
  for (int i = 0; i < n; i++) { X[i] = 1.0; for (int j = 0; j < k; j++) X[(size_t)(j + 1) * n + i] = Xr[(size_t)j * n + i]; }
  {
    int xrank = spsd_lsq(X, n, p, y, b, work, perm, R);
    if (xrank == 0) { rc = -1; goto done; }
    /* E = X(:, perm(1:xrank)) / R(1:xrank,1:xrank): forward substitution on rows */
    for (int i = 0; i < n; i++) {
      for (int j = 0; j < xrank; j++) {
        double s = X[(size_t)perm[j] * n + i];
        for (int l = 0; l < j; l++) s -= E[(size_t)l * n + i] * R[(size_t)j * xrank + l];
        E[(size_t)j * n + i] = s / R[(size_t)j * xrank + j];
      }
      double hh = 0; for (int j = 0; j < xrank; j++) hh += E[(size_t)j * n + i] * E[(size_t)j * n + i];
      h[i] = hh < 0.9999 ? hh : 0.9999;
      adj[i] = 1 / sqrt(1 - h[i]);
    }
    int dfe = n - xrank;
    double ss = 0;
    for (int i = 0; i < n; i++) { double f = 0; for (int j = 0; j < p; j++) f += X[(size_t)j * n + i] * b[j]; r[i] = y[i] - f; ss += r[i] * r[i]; }
    double ols_s = sqrt(ss) / sqrt((double)dfe);
    const double D = sqrt(DBL_EPSILON), tune = 4.685;
    int iter = 0, wxrank = xrank;
    for (int j = 0; j < p; j++) b0[j] = 0;
    for (;;) {
      int moved = iter == 0;
      for (int j = 0; j < p && !moved; j++) { double m = fabs(b[j]) > fabs(b0[j]) ? fabs(b[j]) : fabs(b0[j]); if (fabs(b[j] - b0[j]) > D * m) moved = 1; }
      if (!moved || iter >= 50) break;
      iter++;
      for (int i = 0; i < n; i++) { double f = 0; for (int j = 0; j < p; j++) f += X[(size_t)j * n + i] * b[j]; r[i] = (y[i] - f) * adj[i]; }
      double s = spsd_madsigma(r, n, wxrank, tmp);
      if (s == 0) s = 1;
      for (int i = 0; i < n; i++) w[i] = spsd_bisq(r[i] / (s * tune));
      memcpy(b0, b, (size_t)p * sizeof(double));
      for (int i = 0; i < n; i++) { double sw = sqrt(w[i]); yw[i] = y[i] * sw; for (int j = 0; j < p; j++) Xw[(size_t)j * n + i] = X[(size_t)j * n + i] * sw; }
      wxrank = spsd_lsq(Xw, n, p, yw, b, work, perm2, NULL);
      if (wxrank == 0) for (int j = 0; j < p; j++) b[j] = 0;
    }
    if (s_out) {
      for (int i = 0; i < n; i++) { double f = 0; for (int j = 0; j < p; j++) f += X[(size_t)j * n + i] * b[j]; r[i] = (y[i] - f) * adj[i]; }
      double mad_s = spsd_madsigma(r, n, xrank, tmp);
      double sc = (mad_s > DBL_EPSILON ? mad_s : DBL_EPSILON) * tune;
      double m1 = 0, m2 = 0, mean_d = 0, var_d = 0, delta = 0.0001;
      double *dphi = tmp;
      for (int i = 0; i < n; i++) {
        double u = r[i] / sc, phi = u * spsd_bisq(u);
        dphi[i] = ((u + delta) * spsd_bisq(u + delta) - (u - delta) * spsd_bisq(u - delta)) / (2 * delta);
        m1 += dphi[i]; m2 += (1 - h[i]) * phi * phi;
      }
      m1 /= n; m2 /= (n - xrank); mean_d = m1;
      for (int i = 0; i < n; i++) var_d += (dphi[i] - mean_d) * (dphi[i] - mean_d);
      var_d = n > 1 ? var_d / (n - 1) : 0;
      double K = 1 + ((double)xrank / n) * var_d / (m1 * m1);
      double robust_s = K * sqrt(m2) * sc / fabs(m1);
      double xr2 = (double)xrank * xrank;
      double alt = sqrt((ols_s * ols_s * xr2 + robust_s * robust_s * n) / (xr2 + n));
      *s_out = robust_s > alt ? robust_s : alt;
      if (isnan(robust_s)) *s_out = alt > robust_s ? alt : robust_s;   /* MATLAB max ignores NaN */
    }
  }
done:
  free(X); free(work); free(R); free(E); free(h); free(adj); free(r); free(w); free(b0); free(tmp); free(Xw); free(yw);
  free(perm); free(perm2);
  return rc;
}
/* [p, S, mu] = polyfit(x, y, 3); y = polyval(p, x, S, mu) evaluated at x */
static int spsd_polyfit3_eval(const double *x, const double *y, int n, double *out) {
  double mean = 0, var = 0;
  for (int i = 0; i < n; i++) mean += x[i];
  mean /= n;
  for (int i = 0; i < n; i++) var += (x[i] - mean) * (x[i] - mean);
  double sd = sqrt(var / (n - 1));
  double *A = (double *)malloc((size_t)n * 4 * sizeof(double)), *work = (double *)malloc(((size_t)n * 4 + 2 * (size_t)n + 16) * sizeof(double));
  int perm[4]; double pc[4];
  if (!A || !work) { free(A); free(work); return -1; }
  for (int i = 0; i < n; i++) { double z = (x[i] - mean) / sd; A[i] = z * z * z; A[n + i] = z * z; A[2 * n + i] = z; A[3 * n + i] = 1; }
  spsd_lsq_p(A, n, 4, y, pc, work, perm, NULL, 0);   /* polyfit: qr(A, 0) without pivoting */
  for (int i = 0; i < n; i++) { double z = (x[i] - mean) / sd; out[i] = ((pc[0] * z + pc[1]) * z + pc[2]) * z + pc[3]; }
  free(A); free(work);
  return 0;
}
/* robust_poly_fit(y, x) (maxPolyOrder 25): fitted values and the fitted order */
static int spsd_robust_poly_fit(const double *y, const double *x0, int n, double *fit, int *order) {
  int maxo = 25 < n - 2 ? 25 : n - 2, fitted = 0, have = 0;
  double minAIC = 1e16, xmin = x0[0], xmax;
  if (maxo < 0) { memcpy(fit, y, (size_t)n * sizeof(double)); *order = 0; return 0; }
  for (int i = 1; i < n; i++) if (x0[i] < xmin) xmin = x0[i];
  double *x = (double *)malloc((size_t)n * sizeof(double)), *D = (double *)malloc((size_t)n * (maxo + 1) * sizeof(double));
  double **coef = (double **)calloc((size_t)maxo + 1, sizeof(double *));
  if (!x || !D || !coef) { free(x); free(D); free(coef); return -1; }
  for (int i = 0; i < n; i++) x[i] = x0[i] - xmin + 1;
  xmax = x[0]; for (int i = 1; i < n; i++) if (x[i] > xmax) xmax = x[i];
  for (int j = 0; j <= maxo; j++) for (int i = 0; i < n; i++) D[(size_t)j * n + i] = pow(x[i] / xmax, (double)j);
  for (int j = 0; j <= fitted + 2 && j <= maxo; j++) {
    coef[j] = (double *)malloc((size_t)(j + 1) * sizeof(double));
    double s = NAN;
    if (!coef[j] || spsd_robustfit(D + n, n, j, y, coef[j], &s)) { for (int q = 0; q <= maxo; q++) free(coef[q]); free(coef); free(x); free(D); return -1; }
    int K = j + 1;
    double aic = 2 * K + 0.5 * n * log(s) + 2.0 * K * (K + 1) / (n - K - 1);
    if (aic < minAIC) { minAIC = aic; fitted = j; }
    if (j == fitted + 2) {
      for (int i = 0; i < n; i++) { double f = 0; for (int c = 0; c <= fitted; c++) f += D[(size_t)c * n + i] * coef[fitted][c]; fit[i] = f; }
      have = 1;
    }
  }
  if (!have) { memcpy(fit, y, (size_t)n * sizeof(double)); fitted = 0; }
  *order = fitted;
  for (int q = 0; q <= maxo; q++) free(coef[q]);
  free(coef); free(x); free(D);
  return 0;
}
/* locate_center_of_asymmetric_peak(v) (independent variable 1..n), 0-based result */
static long spsd_peak_center(const double *v0, long n) {
  double mpos = INFINITY; int any = 0;
  for (long i = 0; i < n; i++) if (v0[i] > 0 && v0[i] < mpos) { mpos = v0[i]; any = 1; }
  if (!any) mpos = 0;
  double *v = (double *)malloc((size_t)n * sizeof(double));
  if (!v) return 0;
  for (long i = 0; i < n; i++) v[i] = v0[i] - mpos;
  long mi = -1; double mv = NAN;                         /* find_last_max_value (max ignores NaN) */
  for (long i = 0; i < n; i++) if (!isnan(v[i]) && (isnan(mv) || v[i] >= mv)) { mv = v[i]; mi = i; }
  if (mi < 0) mi = 0;
  double half = mv / 2;
  long fw = -1, bw = -1;
  for (long i = mi; i < n; i++) if (v[i] < half) { fw = i - mi; break; }   /* (find(...) - 1), 0-based offset */
  if (fw >= 0) { if (fw > 10) fw = 10; fw += mi; } else fw = mi;
  for (long i = mi; i >= 0; i--) if (v[i] < half) { bw = i; break; }
  if (bw >= 0) { if (bw < mi - 10) bw = mi - 10; } else bw = mi;
  free(v);
  long L = fw - bw + 1, pc;
  if (L > 3) {
    double *xs = (double *)malloc((size_t)L * sizeof(double)), *ys = (double *)malloc((size_t)L * sizeof(double)), *ft = (double *)malloc((size_t)L * sizeof(double));
    int ord = 0;
    for (long i = 0; i < L; i++) { xs[i] = (double)(bw + i + 1); ys[i] = v0[bw + i]; }
    if (spsd_robust_poly_fit(ys, xs, (int)L, ft, &ord) || (ord < 2 && spsd_polyfit3_eval(xs, ys, (int)L, ft))) memcpy(ft, ys, (size_t)L * sizeof(double));
    long am = 0; for (long i = 1; i < L; i++) if (ft[i] > ft[am] || (isnan(ft[am]) && !isnan(ft[i]))) am = i;
    pc = bw + am;
    free(xs); free(ys); free(ft);
  } else
    pc = (long)floor((bw + 1 + fw + 1) / 2.0 + 0.5) - 1;     /* round((b+f)/2), 1-based */
  double vmax = NAN; for (long i = 0; i < n; i++) if (!isnan(v0[i]) && (isnan(vmax) || v0[i] > vmax)) vmax = v0[i];
  if (bw == 0 && v0[0] == vmax) pc = 0;
  if (fw == n - 1 && v0[n - 1] == vmax) pc = n - 1;
  return pc;
}
/* medfilt1(x, w) with MATLAB's zero padding, odd or even w */
static void spsd_medfilt1(const double *x, long n, long w, double *y, double *tmp) {
  long lo = w % 2 ? (w - 1) / 2 : w / 2, hi = w % 2 ? (w - 1) / 2 : w / 2 - 1;
  for (long k = 0; k < n; k++) {
    long m = 0;
    for (long j = k - lo; j <= k + hi; j++) tmp[m++] = (j >= 0 && j < n) ? x[j] : 0.0;
    y[k] = spsd_median(tmp, m, tmp + m);
  }
}
/* identify_cadences_contaminated_by_dropout */
static int spsd_contaminated(const unsigned char *det, const double *flux, long n, long medw, long standoff,
                             unsigned char *out) {
  double *trend = (double *)malloc((size_t)n * sizeof(double)), *diff = (double *)malloc((size_t)n * sizeof(double));
  double *tmp = (double *)malloc((size_t)(2 * medw + 4) * sizeof(double)), *seg = (double *)malloc((size_t)n * sizeof(double));
  if (!trend || !diff || !tmp || !seg) { free(trend); free(diff); free(tmp); free(seg); return -1; }
  memset(out, 0, (size_t)n);
  for (long i = 0; i < n; i++) trend[i] = NAN;
  for (long i = 0; i < n;) {                 /* regular clusters: runs of ~det */
    if (det[i]) { i++; continue; }
    long a = i; while (i < n && !det[i]) i++;
    long b = i - 1;
    long s = a == 0 ? 0 : a + standoff, e = b == n - 1 ? n - 1 : b - standoff;
    if (s <= e) { spsd_medfilt1(flux + s, e - s + 1, medw, seg, tmp); memcpy(trend + s, seg, (size_t)(e - s + 1) * sizeof(double)); }
  }
  if (isnan(trend[0])) trend[0] = 0;
  if (isnan(trend[n - 1])) trend[n - 1] = 0;
  {                                          /* interp1(find(~nan), trend, find(nan), 'linear', 'extrap') */
    long prev = -1;
    for (long i = 0; i < n; i++) {
      if (isnan(trend[i])) continue;
      if (prev >= 0 && i - prev > 1)
        for (long j = prev + 1; j < i; j++) trend[j] = trend[prev] + (trend[i] - trend[prev]) * (double)(j - prev) / (double)(i - prev);
      prev = i;
    }
  }
  for (long i = 0; i + 1 < n; i++) diff[i] = flux[i + 1] - flux[i];
  diff[n - 1] = 0;
  for (long i = 0; i < n;) {                 /* dropout clusters */
    if (!det[i]) { i++; continue; }
    long a = i; while (i < n && det[i]) i++;
    long b = i - 1, md = a;
    for (long j = a + 1; j <= b; j++) if (diff[j] < diff[md]) md = j;
    long lm = -1;
    for (long j = md; j >= 0; j--) if (diff[j] > 0 && flux[j] > trend[j]) { lm = j; break; }
    lm = lm < 0 ? 0 : lm + 1;                 /* 0-based of (1-based localMaximum + 1) */
    if (lm > n - 1) lm = n - 1;
    long up = 0;
    { long f = -1; for (long j = lm; j >= 0; j--) if (flux[j] <= trend[j]) { f = j; break; } up = f < 0 ? 0 : f; }
    long lmin = -1;
    for (long j = md; j <= n - 2; j++) if (diff[j] > 0 && flux[j] < trend[j]) { lmin = j; break; }
    if (lmin < 0) lmin = n - 1;
    long down = -1;
    for (long j = lmin; j < n; j++) if (flux[j] >= trend[j]) { down = j; break; }
    if (down < 0) down = n - 1;
    for (long j = up; j <= down; j++) out[j] = 1;
  }
  free(trend); free(diff); free(tmp); free(seg);
  return 0;
}
/* remove_false_detections */
static int spsd_remove_false(unsigned char *cad, const double *flux, long n, const double *maxstat) {
  const long MINC = 10, CH = 25, PAD = 3;
  double tmp[4 * 25 + 8], xs[25], ys[25], b[2];
  for (long i = 0; i < n;) {
    if (!cad[i]) { i++; continue; }
    long a = i; while (i < n && cad[i]) i++;
    long c = i - a;
    long pk = a + spsd_peak_center(maxstat + a, c) + 1;        /* 1-based */
    long l0 = pk - PAD - CH + 1 > 1 ? pk - PAD - CH + 1 : 1, l1 = pk - PAD > 1 ? pk - PAD : 1;
    long r0 = pk + PAD < n ? pk + PAD : n, r1 = pk + PAD + CH - 1 < n ? pk + PAD + CH - 1 : n;
    long nl = l1 - l0 + 1, nr = r1 - r0 + 1;
    if (nl > MINC && nr > MINC) {
      double ml = spsd_median(flux + l0 - 1, nl, tmp), mr = spsd_median(flux + r0 - 1, nr, tmp);
      double sd[2];
      for (int side = 0; side < 2; side++) {
        long s0 = side ? r0 : l0, m = side ? nr : nl;
        for (long j = 0; j < m; j++) { xs[j] = (double)(s0 + j); ys[j] = flux[s0 - 1 + j]; }
        if (spsd_robustfit(xs, (int)m, 1, ys, b, NULL)) return -1;
        for (long j = 0; j < m; j++) ys[j] = flux[s0 - 1 + j] - (b[0] + b[1] * xs[j]);
        sd[side] = 1.4826 * spsd_mad1(ys, m, tmp);
      }
      if (fabs(ml - mr) < 3 * ((sd[0] + sd[1]) / 2))
        for (long j = a; j < a + c; j++) cad[j] = 0;
    }
  }
  return 0;
}
/* veto_transit_leading_trailing_clusters (with combine_nearby_clusters, clusterProximity) */
static void spsd_veto(unsigned char *det, const unsigned char *tdet, long n, long prox) {
  long *ds = (long *)malloc((size_t)n * sizeof(long)), *de = (long *)malloc((size_t)n * sizeof(long));
  long nd = 0;
  if (!ds || !de) { free(ds); free(de); return; }
  for (long i = 0; i < n;) {
    if (!det[i]) { i++; continue; }
    long a = i; while (i < n && det[i]) i++;
    if (nd > 0 && a <= de[nd - 1] + prox + 1) de[nd - 1] = i - 1;   /* combined cluster: [members], last = i-1 */
    else { ds[nd] = a; de[nd] = i - 1; nd++; }
  }
  /* combined clusters keep their member indices only (cadences between members are not in the cluster) */
  unsigned char *orig = (unsigned char *)malloc((size_t)n);
  if (!orig) { free(ds); free(de); return; }
  memcpy(orig, det, (size_t)n);
  for (long i = 0; i < n;) {
    if (!tdet[i]) { i++; continue; }
    long ta = i; while (i < n && tdet[i]) i++;
    long tb = i - 1, lead = -1, trail = -1;
    for (long k = 0; k < nd; k++) { if (de[k] + 1 == ta) lead = k; if (ds[k] - 1 == tb) trail = k; }
    if (lead >= 0) for (long j = ds[lead]; j <= de[lead]; j++) if (orig[j]) det[j] = 0;
    if (trail >= 0) for (long j = ds[trail]; j <= de[trail]; j++) if (orig[j]) det[j] = 0;
  }
  free(orig); free(ds); free(de);
}
/* The whole decision: out[i] = 1 for SPSD (dropout or flare) cadences. flux = the detrended flux NASA
 * passes (tpsResults(:,1).detrendedFluxTimeSeries: the flux after harmonics removal and the first pulse's
 * positive-outlier haircut; kr_search's flux.f64). Returns the number of flagged cadences, or -1. */
static long spsd_cadences(const spsd_acc *a, const double *flux, double cpd, double medfilt_days,
                          double standoff_days, long prox, unsigned char *out) {
  long n = a->n, nflag = 0;
  if (n <= 0) return 0;
  long medw = (long)floor(medfilt_days * cpd + 0.5), so = (long)floor(standoff_days * cpd + 0.5);
  unsigned char *dd = (unsigned char *)malloc((size_t)n), *fd = (unsigned char *)malloc((size_t)n);
  unsigned char *td = (unsigned char *)malloc((size_t)n), *tf = (unsigned char *)malloc((size_t)n);
  unsigned char *fc = (unsigned char *)calloc((size_t)n, 1);
  if (!dd || !fd || !td || !tf || !fc) { free(dd); free(fd); free(td); free(tf); free(fc); return -1; }
  int any_d = 0, any_f = 0, any_t = 0, any_tf = 0;
  for (long i = 0; i < n; i++) {
    dd[i] = a->d_any[i] && a->d_all[i]; fd[i] = a->f_any[i] && a->f_all[i];
    td[i] = a->t_thr[i] && a->t_gt_d[i]; tf[i] = a->t_thr[i] && a->t_gt_f[i];
    any_d |= dd[i]; any_f |= fd[i]; any_t |= td[i]; any_tf |= tf[i];
  }
  long c_dany = 0, c_fany = 0, c_dd0 = 0, c_fd0 = 0, c_dd1 = 0, c_fd1 = 0, c_dc = 0, c_fc = 0;
  for (long i = 0; i < n; i++) { c_dany += a->d_any[i]; c_fany += a->f_any[i]; c_dd0 += dd[i]; c_fd0 += fd[i]; }
  if (any_d && any_t) spsd_veto(dd, td, n, prox);
  if (any_f && any_tf) spsd_veto(fd, tf, n, prox);
  for (long i = 0; i < n; i++) { c_dd1 += dd[i]; c_fd1 += fd[i]; }
  memset(out, 0, (size_t)n);
  int rc = 0;
  any_d = any_f = 0;
  for (long i = 0; i < n; i++) { any_d |= dd[i]; any_f |= fd[i]; }
  if (any_f) {
    if (spsd_contaminated(fd, flux, n, medw, so, fc)) rc = -1;
    for (long i = 0; i < n; i++) c_fc += fc[i];
    if (!rc && spsd_remove_false(fc, flux, n, a->maxdrop)) rc = -1;
    for (long i = 0; i < n; i++) out[i] |= fc[i];
  }
  if (any_d && !rc) {
    if (spsd_contaminated(dd, flux, n, medw, so, fc)) rc = -1;
    for (long i = 0; i < n; i++) c_dc += fc[i];
    if (!rc && spsd_remove_false(fc, flux, n, a->maxdrop)) rc = -1;
    for (long i = 0; i < n; i++) out[i] |= fc[i];
  }
  for (long i = 0; i < n; i++) nflag += out[i];
  if (getenv("KR_SPSD_DEBUG"))   /* cadence counts at each step: above threshold, > transit stat at all durations,
                                    after the transit veto, widened, after remove_false_detections (union) */
    fprintf(stderr, "spsd_debug drop %ld %ld %ld %ld flare %ld %ld %ld %ld final %ld\n", c_dany, c_dd0, c_dd1, c_dc,
            c_fany, c_fd0, c_fd1, c_fc, nflag);
  free(dd); free(fd); free(td); free(tf); free(fc);
  return rc ? -1 : nflag;
}
#endif
