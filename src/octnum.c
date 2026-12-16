/* octnum.c - Octave-faithful numerical primitives for the C ports of NASA's gap filling.
 * See octnum.h for the rules each function follows. */
#include <complex.h>
#include <fftw3.h>
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "octnum.h"

/* ------------------------------------------------------------------ BLAS / LAPACK prototypes */
typedef size_t flen; /* hidden Fortran string lengths (gfortran) */

extern double ddot_(const int *n, const double *x, const int *incx, const double *y, const int *incy);
extern void dgemv_(const char *trans, const int *m, const int *n, const double *alpha, const double *a,
                   const int *lda, const double *x, const int *incx, const double *beta, double *y,
                   const int *incy, flen);
extern void dgemm_(const char *ta, const char *tb, const int *m, const int *n, const int *k,
                   const double *alpha, const double *a, const int *lda, const double *b, const int *ldb,
                   const double *beta, double *c, const int *ldc, flen, flen);
extern void dsyrk_(const char *uplo, const char *trans, const int *n, const int *k, const double *alpha,
                   const double *a, const int *lda, const double *beta, double *c, const int *ldc, flen,
                   flen);
extern void dgeqp3_(const int *m, const int *n, double *a, const int *lda, int *jpvt, double *tau,
                    double *work, const int *lwork, int *info);
extern void dgeqrf_(const int *m, const int *n, double *a, const int *lda, double *tau, double *work,
                    const int *lwork, int *info);
extern void dorgqr_(const int *m, const int *n, const int *k, double *a, const int *lda, const double *tau,
                    double *work, const int *lwork, int *info);
extern void dtrtrs_(const char *uplo, const char *trans, const char *diag, const int *n, const int *nrhs,
                    const double *a, const int *lda, double *b, const int *ldb, int *info, flen, flen, flen);
extern void dgetrf_(const int *m, const int *n, double *a, const int *lda, int *ipiv, int *info);
extern void dgetrs_(const char *t, const int *n, const int *nrhs, const double *a, const int *lda,
                    const int *ipiv, double *b, const int *ldb, int *info, flen);
extern void dpotrf_(const char *uplo, const int *n, double *a, const int *lda, int *info, flen);
extern void dpotrs_(const char *uplo, const int *n, const int *nrhs, const double *a, const int *lda,
                    double *b, const int *ldb, int *info, flen);
extern void dgelsd_(const int *m, const int *n, const int *nrhs, double *a, const int *lda, double *b,
                    const int *ldb, double *s, const double *rcond, int *rank, double *work,
                    const int *lwork, int *iwork, int *info);
extern void dgesvd_(const char *jobu, const char *jobvt, const int *m, const int *n, double *a,
                    const int *lda, double *s, double *u, const int *ldu, double *vt, const int *ldvt,
                    double *work, const int *lwork, int *info, flen, flen);
extern void dgtsv_(const int *n, const int *nrhs, double *dl, double *d, double *du, double *b,
                   const int *ldb, int *info);
extern void dptsv_(const int *n, const int *nrhs, double *d, double *e, double *b, const int *ldb,
                   int *info);

static const int I1 = 1;
static const double D1 = 1.0, D0 = 0.0;

/* ------------------------------------------------------------------ sorting & statistics */

static int cmp_asc(const void *a, const void *b) {
  double x = *(const double *)a, y = *(const double *)b;
  int nx = isnan(x), ny = isnan(y);
  if (nx || ny) return nx - ny;          /* NaN last */
  return (x > y) - (x < y);
}

static int cmp_desc(const void *a, const void *b) {
  double x = *(const double *)a, y = *(const double *)b;
  int nx = isnan(x), ny = isnan(y);
  if (nx || ny) return ny - nx;          /* NaN first */
  return (x < y) - (x > y);
}

void on_sort(double *x, int n) { if (n > 1) qsort(x, (size_t)n, sizeof(double), cmp_asc); }
void on_sort_descend(double *x, int n) { if (n > 1) qsort(x, (size_t)n, sizeof(double), cmp_desc); }

double on_sum(const double *x, int n) {
  double s = 0.0;
  for (int i = 0; i < n; i++) s += x[i];
  return s;
}

double on_mean(const double *x, int n) { return n > 0 ? on_sum(x, n) / n : NAN; }

double on_var(const double *x, int n) {
  if (n <= 0) return NAN;
  if (n == 1) return isfinite(x[0]) ? 0.0 : NAN;
  double m = on_sum(x, n) / n, s = 0.0;
  for (int i = 0; i < n; i++) { double d = x[i] - m; s += d * d; }
  return s / (n - 1);
}

double on_std(const double *x, int n) { return sqrt(on_var(x, n)); }

double on_pow2(double x) { return pow(x, 2.0); }

/* k-th smallest (0-based) of x[0..n-1] in place (Hoare partition; x reordered). No NaNs. Returns the value;
 * afterwards x[0..k-1] <= x[k] <= x[k+1..n-1]. Used where only order statistics are needed: the value is the
 * same number a full sort puts at position k (equal values are interchangeable bitwise, except +0/-0, which
 * callers that care handle). */
double on_select(double *x, int n, int k) {
  int lo = 0, hi = n - 1;
  while (lo < hi) {
    double pv = x[lo + (hi - lo) / 2];
    int i = lo, j = hi;
    while (i <= j) {
      while (x[i] < pv) i++;
      while (x[j] > pv) j--;
      if (i <= j) { double t = x[i]; x[i] = x[j]; x[j] = t; i++; j--; }
    }
    if (k <= j) hi = j; else if (k >= i) lo = i; else break;
  }
  return x[k];
}

static double min_of(const double *x, int n) { double m = x[0]; for (int i = 1; i < n; i++) if (x[i] < m) m = x[i]; return m; }

double on_median(const double *x, int n) {
  if (n <= 0) return NAN;
  if (n == 1) return x[0];
  double *s = malloc((size_t)n * sizeof(double));
  if (!s) return NAN;
  for (int i = 0; i < n; i++) {
    if (isnan(x[i])) { free(s); return NAN; }
    s[i] = x[i];
  }
  int k = (n + 1) / 2;                  /* 1-based */
  /* speed: selection instead of a full sort gives the same order statistics; only a zero there could be
     +0 or -0 depending on the stable sort's order of ties, so zeros take the original full-sort path */
  double lo = on_select(s, n, k - 1), hi = 0;
  int sortpath = lo == 0;
  if (!sortpath && n % 2 == 0) { hi = min_of(s + k, n - k); sortpath = hi == 0; }
  if (sortpath) {
    for (int i = 0; i < n; i++) s[i] = x[i];
    on_sort(s, n);
    lo = s[k - 1]; hi = n % 2 == 0 ? s[k] : 0;
  }
  double m = lo;
  if (n % 2 == 0) m += (hi - m) / 2;
  free(s);
  return m;
}

double on_mad1(const double *x, int n) {
  if (n <= 0) return NAN;
  int allnan = 1, allinf = 1;
  for (int i = 0; i < n; i++) { allnan = allnan && isnan(x[i]); allinf = allinf && isinf(x[i]); }
  if (allnan || allinf) return NAN;
  if (n == 1) return 0.0;
  double *s = malloc((size_t)n * sizeof(double)), *v = malloc((size_t)n * sizeof(double));
  if (!s || !v) { free(s); free(v); return NAN; }
  int nn = 0, anyinf = 0;
  for (int i = 0; i < n; i++)
    if (!isnan(x[i])) { s[nn++] = x[i]; anyinf = anyinf || isinf(x[i]); }
  on_sort(s, nn);
  int k = (nn + 1) / 2;
  double c, m;
  if (nn % 2) {
    c = s[k - 1];
    for (int i = 0; i < nn; i++) v[i] = fabs(s[i] - c);
    on_sort(v, nn);
    m = v[k - 1];
  } else {
    c = (s[k - 1] + s[k]) / 2;
    for (int i = 0; i < nn; i++) v[i] = fabs(s[i] - c);
    on_sort(v, nn);
    m = (v[k - 1] + v[k]) / 2;
  }
  if (anyinf) m = INFINITY;
  free(s); free(v);
  return m;
}

double on_norm2(const double *x, int n) { /* liboctave oct-norm.cc, norm_accumulator_2 */
  double scl = 0.0, sum = 1.0;
  for (int i = 0; i < n; i++) {
    double t = fabs(x[i]);
    if (scl == t) sum += 1;
    else if (scl < t) { sum *= (scl / t) * (scl / t); sum += 1; scl = t; }
    else if (t != 0) sum += (t / scl) * (t / scl);
  }
  return scl * sqrt(sum);
}

/* ------------------------------------------------------------------ products with Octave's dispatch */

void on_mtv(const double *A, int m, int k, const double *y, double *out) {
  if (k <= 0) return;
  if (m <= 0) { for (int j = 0; j < k; j++) out[j] = 0.0; return; }
  if (k == 1) { out[0] = m == 1 ? A[0] * y[0] : ddot_(&m, A, &I1, y, &I1); return; }
  dgemv_("T", &m, &k, &D1, A, &m, y, &I1, &D0, out, &I1, 1);
}

void on_mv(const double *A, int m, int k, const double *x, double *out) {
  if (m <= 0) return;
  if (k <= 0) { for (int i = 0; i < m; i++) out[i] = 0.0; return; }
  if (k == 1) { for (int i = 0; i < m; i++) out[i] = A[i] * x[0]; return; }   /* matrix * scalar */
  if (m == 1) { out[0] = ddot_(&k, A, &I1, x, &I1); return; }
  dgemv_("N", &m, &k, &D1, A, &m, x, &I1, &D0, out, &I1, 1);
}

double on_dot_same(const double *x, int n) {
  if (n <= 0) return 0.0;
  if (n == 1) return x[0] * x[0];
  double c = 0.0;
  dsyrk_("U", "T", &I1, &n, &D1, x, &n, &D0, &c, &I1, 1, 1);
  return c;
}

/* Octave's MatrixType probe for a full square matrix (MatrixType.cc, matrix_real_probe) */
enum { MT_FULL, MT_UPPER, MT_LOWER, MT_HERM };
static int probe_type(const double *A, int n) {
  int upper = 1, lower = 1, herm = 1;
  for (int j = 0; j < n && upper; j++) {
    double d = A[(size_t)j * n + j];
    upper = upper && (d != 0);
    lower = lower && (d != 0);
    herm = herm && (d > 0);
  }
  for (int j = 0; j < n && (upper || lower || herm); j++)
    for (int i = 0; i < j; i++) {
      double aij = A[(size_t)j * n + i], aji = A[(size_t)i * n + j];
      lower = lower && (aij == 0);
      upper = upper && (aji == 0);
      herm = herm && (aij == aji && aij * aij < A[(size_t)i * n + i] * A[(size_t)j * n + j]);
    }
  return upper ? MT_UPPER : lower ? MT_LOWER : herm ? MT_HERM : MT_FULL;
}

static double norm1(const double *A, int m, int n) {
  double best = 0.0;
  for (int j = 0; j < n; j++) {
    double s = 0.0;
    for (int i = 0; i < m; i++) s += fabs(A[(size_t)j * m + i]);
    if (isnan(s)) return NAN;
    if (s > best) best = s;
  }
  return best;
}

/* Matrix::lssolve (dgelsd, rcond = -1), square case, B (n x nrhs) in place */
static int lssolve_sq(const double *Ain, int n, double *B, int nrhs) {
  double anorm = norm1(Ain, n, n);
  if (isinf(anorm)) { for (int i = 0; i < n * nrhs; i++) B[i] = 0.0; return 0; }
  if (isnan(anorm)) { for (int i = 0; i < n * nrhs; i++) B[i] = NAN; return 0; }
  int smlsiz = 25, nlvl = (int)log2((double)n / (smlsiz + 1)) + 1, info = 0, rank = 0, lwork = -1;
  if (nlvl < 0) nlvl = 0;
  int liwork = 3 * n * nlvl + 11 * n + 64;
  double *A = malloc((size_t)n * n * sizeof(double)), *s = malloc((size_t)n * sizeof(double));
  int *iw = malloc((size_t)liwork * sizeof(int));
  double rc = -1.0, wq = 0.0;
  int rcd = -1;
  if (A && s && iw) {
    memcpy(A, Ain, (size_t)n * n * sizeof(double));
    dgelsd_(&n, &n, &nrhs, A, &n, B, &n, s, &rc, &rank, &wq, &lwork, iw, &info);
    lwork = (int)wq;
    double *w = malloc((size_t)(lwork > 1 ? lwork : 1) * sizeof(double));
    if (w) {
      memcpy(A, Ain, (size_t)n * n * sizeof(double));
      dgelsd_(&n, &n, &nrhs, A, &n, B, &n, s, &rc, &rank, w, &lwork, iw, &info);
      rcd = info ? -1 : 0;
      free(w);
    }
  }
  free(A); free(s); free(iw);
  return rcd;
}

int on_mldivide(const double *A, int n, double *B, int nrhs, int *singular) {
  if (singular) *singular = 0;
  if (n <= 0 || nrhs <= 0) return 0;
  if (n == 1) { for (int j = 0; j < nrhs; j++) B[j] = B[j] / A[0]; return 0; }
  int type = probe_type(A, n), info = 0;
  if (type == MT_UPPER || type == MT_LOWER) {
    dtrtrs_(type == MT_UPPER ? "U" : "L", "N", "N", &n, &nrhs, A, &n, B, &n, &info, 1, 1, 1);
    return info < 0 ? -1 : 0;
  }
  double *W = malloc((size_t)n * n * sizeof(double));
  if (!W) return -1;
  memcpy(W, A, (size_t)n * n * sizeof(double));
  if (type == MT_HERM) {
    dpotrf_("L", &n, W, &n, &info, 1);
    if (info == 0) {
      dpotrs_("L", &n, &nrhs, W, &n, B, &n, &info, 1);
      free(W);
      return info ? -1 : 0;
    }
    memcpy(W, A, (size_t)n * n * sizeof(double));   /* not positive definite: full LU */
  }
  int *ipiv = malloc((size_t)n * sizeof(int));
  if (!ipiv) { free(W); return -1; }
  dgetrf_(&n, &n, W, &n, ipiv, &info);
  int rc;
  if (info != 0) {                                   /* exactly singular: least squares */
    if (singular) *singular = 1;
    rc = lssolve_sq(A, n, B, nrhs);
  } else {
    dgetrs_("N", &n, &nrhs, W, &n, ipiv, B, &n, &info, 1);
    rc = info ? -1 : 0;
  }
  free(ipiv); free(W);
  return rc;
}

int on_mrdivide(const double *A, int m, int n, const double *R, double *E) {
  if (m <= 0 || n <= 0) return 0;
  if (n == 1) { for (int i = 0; i < m; i++) E[i] = A[i] / R[0]; return 0; }
  double *At = malloc((size_t)n * m * sizeof(double));
  if (!At) return -1;
  for (int i = 0; i < m; i++) for (int j = 0; j < n; j++) At[(size_t)i * n + j] = A[(size_t)j * m + i];
  int type = probe_type(R, n), info = 0, rc = 0;
  if (type == MT_UPPER || type == MT_LOWER) {
    dtrtrs_(type == MT_UPPER ? "U" : "L", "T", "N", &n, &m, R, &n, At, &n, &info, 1, 1, 1);
    rc = info < 0 ? -1 : 0;
  } else {
    double *Rt = malloc((size_t)n * n * sizeof(double));
    if (!Rt) { free(At); return -1; }
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) Rt[(size_t)i * n + j] = R[(size_t)j * n + i];
    rc = on_mldivide(Rt, n, At, m, NULL);
    free(Rt);
  }
  for (int i = 0; i < m; i++) for (int j = 0; j < n; j++) E[(size_t)j * m + i] = At[(size_t)i * n + j];
  free(At);
  return rc;
}

void on_qr_free(on_qr_t *q) {
  if (!q) return;
  free(q->Q); free(q->R); free(q->perm);
  memset(q, 0, sizeof *q);
}

/* speed: the stitch makes ~156k small QRs per star. LAPACK's workspace query depends only on the routine and
 * the shape, so its answer is cached per (routine, m, n) and the same lwork is passed as before (the blocking
 * LAPACK picks from lwork, and so every number, is unchanged); the work array is one grow-only buffer.
 * Not thread-safe (one star per process). */
typedef struct { int kind, m, n, lwork; } qr_lw_t;
static qr_lw_t qr_lw[16];
static int qr_nlw;
static double *qr_work;
static size_t qr_work_cap;
static int qr_lwork(int kind, int m, int n, double *A, int *jpvt, double *tau) {   /* kind 0 geqrf, 1 geqp3, 2 orgqr */
  for (int i = 0; i < qr_nlw; i++) if (qr_lw[i].kind == kind && qr_lw[i].m == m && qr_lw[i].n == n) return qr_lw[i].lwork;
  int info = 0, lwork = -1;
  double wq = 0.0;
  if (kind == 1) dgeqp3_(&m, &n, A, &m, jpvt, tau, &wq, &lwork, &info);
  else if (kind == 0) dgeqrf_(&m, &n, A, &m, tau, &wq, &lwork, &info);
  else dorgqr_(&m, &n, &n, A, &m, tau, &wq, &lwork, &info);
  lwork = (int)wq; if (lwork < 1) lwork = 1;
  if (qr_nlw == (int)(sizeof qr_lw / sizeof qr_lw[0])) { memmove(qr_lw, qr_lw + 1, sizeof qr_lw - sizeof qr_lw[0]); qr_nlw--; }
  qr_lw[qr_nlw++] = (qr_lw_t){kind, m, n, lwork};
  return lwork;
}
static double *qr_work_get(int lwork) {
  if ((size_t)lwork > qr_work_cap) {
    double *w = realloc(qr_work, (size_t)lwork * sizeof(double));
    if (!w) return NULL;
    qr_work = w; qr_work_cap = (size_t)lwork;
  }
  return qr_work;
}

int on_qr_econ(const double *X, int m, int n, int pivot, int want_q, on_qr_t *out) {
  memset(out, 0, sizeof *out);
  if (m < n || n < 1) return -1;
  out->m = m; out->n = n;
  double *A = malloc((size_t)m * n * sizeof(double)), *tau = malloc((size_t)n * sizeof(double));
  int *jpvt = pivot ? calloc((size_t)n, sizeof(int)) : NULL;
  out->R = calloc((size_t)n * n, sizeof(double));
  int info = 0, lwork, rc = -1;
  double *work;
  if (!A || !tau || !out->R || (pivot && !jpvt)) goto done;
  memcpy(A, X, (size_t)m * n * sizeof(double));
  lwork = qr_lwork(pivot ? 1 : 0, m, n, A, jpvt, tau);
  if (!(work = qr_work_get(lwork))) goto done;
  if (pivot) dgeqp3_(&m, &n, A, &m, jpvt, tau, work, &lwork, &info);
  else dgeqrf_(&m, &n, A, &m, tau, work, &lwork, &info);
  if (info) goto done;
  for (int j = 0; j < n; j++) for (int i = 0; i <= j; i++) out->R[(size_t)j * n + i] = A[(size_t)j * m + i];
  if (want_q) {
    lwork = qr_lwork(2, m, n, A, NULL, tau);
    if (!(work = qr_work_get(lwork))) goto done;
    dorgqr_(&m, &n, &n, A, &m, tau, work, &lwork, &info);
    if (info) goto done;
    out->Q = A; A = NULL;
  }
  if (pivot) {
    for (int j = 0; j < n; j++) jpvt[j] -= 1;
    out->perm = jpvt; jpvt = NULL;
  }
  rc = 0;
done:
  free(A); free(tau); free(jpvt);
  if (rc) on_qr_free(out);
  return rc;
}

/* ------------------------------------------------------------------ polynomials */

void on_polyfit_free(on_polyfit_s *S) {
  if (!S) return;
  free(S->X); free(S->R);
  memset(S, 0, sizeof *S);
}

int on_polyfit(const double *x, const double *y, int nx, int order, int use_mu, double *p,
               on_polyfit_s *S) {
  memset(S, 0, sizeof *S);
  int nc = order + 1;
  if (nx < 1 || order < 0 || order >= nx) return -1;  /* Octave's rank-deficient branch not needed */
  S->nx = nx; S->nc = nc; S->use_mu = use_mu;
  double *xs = malloc((size_t)nx * sizeof(double)), *d = malloc((size_t)nx * sizeof(double));
  double *qty = malloc((size_t)nc * sizeof(double)), *yf = malloc((size_t)nx * sizeof(double));
  S->X = malloc((size_t)nx * nc * sizeof(double));
  on_qr_t qr;
  memset(&qr, 0, sizeof qr);
  int rc = -1;
  if (!xs || !d || !qty || !yf || !S->X) goto done;
  if (use_mu) {
    S->mu[0] = on_mean(x, nx); S->mu[1] = on_std(x, nx);
    for (int i = 0; i < nx; i++) xs[i] = (x[i] - S->mu[0]) / S->mu[1];
  } else memcpy(xs, x, (size_t)nx * sizeof(double));
  for (int i = 0; i < nx; i++) d[i] = 1.0;              /* vander.m: d = 1; d .*= c */
  for (int j = nc - 1; j >= 0; j--) {
    memcpy(S->X + (size_t)j * nx, d, (size_t)nx * sizeof(double));
    for (int i = 0; i < nx; i++) d[i] *= xs[i];
  }
  if (on_qr_econ(S->X, nx, nc, 1, 1, &qr)) goto done;
  on_mtv(qr.Q, nx, nc, y, qty);                         /* q' * y */
  if (on_mldivide(qr.R, nc, qty, 1, NULL)) goto done;   /* r \ (q' * y) */
  for (int j = 0; j < nc; j++) p[qr.perm[j]] = qty[j];  /* p(k) = p */
  S->R = qr.R; qr.R = NULL;
  on_mv(S->X, nx, nc, p, yf);                           /* yf = v * p */
  for (int i = 0; i < nx; i++) yf[i] = yf[i] - y[i];
  S->normr = on_norm2(yf, nx);
  S->df = nx - nc > 0 ? nx - nc : 0;
  rc = 0;
done:
  free(xs); free(d); free(qty); free(yf);
  on_qr_free(&qr);
  if (rc) on_polyfit_free(S);
  return rc;
}

void on_polyval(const double *p, int nc, const double *x, int n, const double *mu, double *y) {
  for (int i = 0; i < n; i++) {
    double xi = mu ? (x[i] - mu[0]) / mu[1] : x[i];
    double v = p[0];
    for (int j = 1; j < nc; j++) v = v * xi + p[j];
    y[i] = v;
  }
}

static const double tinv975_table[9999] = {
#include "octnum_tinv.inc"
};

double on_tinv975(int df) {
  if (df < 1) return NAN;
  if (df < 10000) return tinv975_table[df - 1];
  return 1.9599639845400545;
}

int on_polyconf(const double *p, const double *x, int n, const on_polyfit_s *S, double *y, double *delta) {
  int nc = S->nc;
  if (n <= 0) return 0;
  double *xs = malloc((size_t)n * sizeof(double));
  if (!xs) return -1;
  for (int i = 0; i < n; i++) xs[i] = S->use_mu ? (x[i] - S->mu[0]) / S->mu[1] : x[i];
  on_polyval(p, nc, xs, n, NULL, y);
  if (!delta) { free(xs); return 0; }
  int rc = -1;
  double *A = malloc((size_t)n * nc * sizeof(double)), *E = malloc((size_t)n * nc * sizeof(double));
  on_qr_t qr;
  memset(&qr, 0, sizeof qr);
  if (!A || !E) goto done;
  for (int i = 0; i < n; i++) A[(size_t)(nc - 1) * n + i] = 1.0;
  for (int j = nc - 2; j >= 0; j--)
    for (int i = 0; i < n; i++) A[(size_t)j * n + i] = xs[i] * A[(size_t)(j + 1) * n + i];
  if (on_qr_econ(S->X, S->nx, nc, 0, 0, &qr)) goto done;      /* [~, R0] = qr(S.X, 0); speed: R only (taken before dorgqr), Q unused */
  if (on_mrdivide(A, n, nc, qr.R, E)) goto done;               /* E = A / R0 */
  double crit = on_tinv975(S->df), s = S->normr / sqrt((double)S->df), cs = crit * s;
  for (int i = 0; i < n; i++) {
    double e2 = 0.0;
    for (int j = 0; j < nc; j++) { double v = E[(size_t)j * n + i]; e2 += v * v; }
    double e = sqrt(e2);
    e = sqrt(1 + (n == 1 ? pow(e, 2.0) : e * e));
    delta[i] = S->df == 0 ? INFINITY : cs * e;
  }
  rc = 0;
done:
  free(xs); free(A); free(E);
  on_qr_free(&qr);
  return rc;
}

/* ------------------------------------------------------------------ interpolation */

/* number of t[0..n-1] (ascending) that are <= v, i.e. Octave's lookup(t, v) */
static int lookup_count(const double *t, int n, double v) {
  int lo = 0, hi = n;
  while (lo < hi) { int mid = lo + (hi - lo) / 2; if (t[mid] <= v) lo = mid + 1; else hi = mid; }
  return lo;
}

void on_interp1_linear(const double *x, const double *y, int nx, const double *xi, int ni, double extrap,
                       double *yi) {
  double minx = x[0] < x[nx - 1] ? x[0] : x[nx - 1], maxx = x[0] < x[nx - 1] ? x[nx - 1] : x[0];
  for (int k = 0; k < ni; k++) {
    double v = xi[k];
    if (v < minx || !(v <= maxx)) { yi[k] = extrap; continue; }
    int i = lookup_count(x, nx, v);                     /* lookup(x, v, "lr") */
    if (i < 1) i = 1;
    if (i > nx - 1) i = nx - 1;
    i -= 1;
    /* Octave 8.4 interp1 "linear": pp with coefs [dy./dx, y], evaluated by ppval */
    double slope = (y[i + 1] - y[i]) / (x[i + 1] - x[i]);
    yi[k] = slope * (v - x[i]) + y[i];
  }
}

void on_interp1_nearest_extrap(const double *x, const double *y, int nx, const double *xi, int ni,
                               double *yi) {
  if (nx < 2) { for (int k = 0; k < ni; k++) yi[k] = nx == 1 ? y[0] : NAN; return; }
  double *mid = malloc((size_t)(nx - 1) * sizeof(double));
  if (!mid) return;
  for (int i = 0; i < nx - 1; i++) mid[i] = 0.5 * (x[i] + x[i + 1]);
  for (int k = 0; k < ni; k++) yi[k] = y[lookup_count(mid, nx - 1, xi[k])];
  free(mid);
}

/* spline.m (not-a-knot, Octave 8.4) followed by ppval at xi, extrapolating with the end pieces */
int on_interp1_spline_extrap(const double *x, const double *y, int n, const double *xi, int ni, double *yi) {
  if (n < 2) return -1;
  /* spline.m repairs NaN ordinates first (not ported): unsupported, so the caller falls back */
  for (int i = 0; i < n; i++) if (isnan(y[i])) return -1;
  if (n == 2) {
    double b = (y[1] - y[0]) / (x[1] - x[0]);
    for (int k = 0; k < ni; k++) yi[k] = b * (xi[k] - x[0]) + y[0];
    return 0;
  }
  if (n == 3) {
    double c = (y[0] - y[2]) / ((x[2] - x[0]) * (x[1] - x[2])) + (y[1] - y[0]) / ((x[1] - x[0]) * (x[1] - x[2]));
    double b = (y[1] - y[0]) * (x[2] - x[0]) / ((x[1] - x[0]) * (x[2] - x[1])) +
               (y[0] - y[2]) * (x[1] - x[0]) / ((x[2] - x[0]) * (x[2] - x[1]));
    for (int k = 0; k < ni; k++) { double t = xi[k] - x[0]; yi[k] = (c * t + b) * t + y[0]; }
    return 0;
  }
  int rc = -1, m = n - 2, info = 0;
  double *h = malloc((size_t)n * sizeof(double)), *c = calloc((size_t)n, sizeof(double));
  double *b = malloc((size_t)n * sizeof(double)), *dd = malloc((size_t)n * sizeof(double));
  double *g = malloc((size_t)n * sizeof(double)), *dg = malloc((size_t)n * sizeof(double));
  double *ldg = malloc((size_t)n * sizeof(double)), *udg = malloc((size_t)n * sizeof(double));
  if (!h || !c || !b || !dd || !g || !dg || !ldg || !udg) goto done;
  for (int i = 0; i < n - 1; i++) h[i] = x[i + 1] - x[i];
  g[0] = 3 / (h[0] + h[1]) * (y[2] - y[1] - h[1] / h[0] * (y[1] - y[0]));
  g[n - 3] = 3 / (h[n - 2] + h[n - 3]) * (h[n - 3] / h[n - 2] * (y[n - 1] - y[n - 2]) - (y[n - 2] - y[n - 3]));
  if (n > 4) {
    for (int i = 1; i <= n - 4; i++)
      g[i] = 3 * (y[i + 2] - y[i + 1]) / h[i + 1] - 3 * (y[i + 1] - y[i]) / h[i];
    for (int i = 0; i < m; i++) dg[i] = 2 * (h[i] + h[i + 1]);
    dg[0] = dg[0] - h[0];
    dg[m - 1] = dg[m - 1] - h[n - 2];
    for (int i = 0; i < m - 1; i++) { ldg[i] = h[i + 1]; udg[i] = h[i + 1]; }
    udg[0] = udg[0] - h[0];
    ldg[m - 2] = ldg[m - 2] - h[n - 2];
    dgtsv_(&m, &I1, ldg, dg, udg, g, &m, &info);         /* sparse tridiagonal \ g */
    if (info) goto done;
  } else {                                               /* n == 4: 2 x 2 sparse solve */
    double d1 = h[0] + 2 * h[1], d2 = 2 * h[1] + h[2], l = h[1] - h[2], u = h[1] - h[0];
    if (l == 0 && u == 0) { g[0] = g[0] / d1; g[1] = g[1] / d2; }
    else if (l == 0) { g[1] = g[1] / d2; g[0] = (g[0] - g[1] * u) / d1; }
    else if (u == 0) { g[0] = g[0] / d1; g[1] = (g[1] - g[0] * l) / d2; }
    else if (l == u) {
      double dv[2] = {d1, d2}, ev[1] = {l};
      dptsv_(&m, &I1, dv, ev, g, &m, &info);
      if (info) goto done;
    } else {
      double dv[2] = {d1, d2}, lv[1] = {l}, uv[1] = {u};
      dgtsv_(&m, &I1, lv, dv, uv, g, &m, &info);
      if (info) goto done;
    }
  }
  for (int i = 0; i < m; i++) c[i + 1] = g[i];
  c[0] = c[1] + h[0] / h[1] * (c[1] - c[2]);
  c[n - 1] = c[n - 2] + h[n - 2] / h[n - 3] * (c[n - 2] - c[n - 3]);
  for (int i = 0; i < n - 1; i++) {
    b[i] = (y[i + 1] - y[i]) / h[i] - h[i] / 3 * (c[i + 1] + 2 * c[i]);
    dd[i] = (c[i + 1] - c[i]) / (3 * h[i]);
  }
  for (int k = 0; k < ni; k++) {
    int i = lookup_count(x + 1, n - 2, xi[k]);           /* lookup(breaks, xi, "lr") - 1 */
    double t = xi[k] - x[i];
    yi[k] = ((dd[i] * t + c[i]) * t + b[i]) * t + y[i];
  }
  rc = 0;
done:
  free(h); free(c); free(b); free(dd); free(g); free(dg); free(ldg); free(udg);
  return rc;
}

/* ------------------------------------------------------------------ Savitzky-Golay */

/* Row 1 of pinv(C), C(i, j) = (i - row)^(j - 1), i = 1..n, j = 1..p+1 (sgolay.m, m = 0), computed
 * as Matrix::pseudo_inverse does: economy dgesvd, then (Vr * D) * Ur' through xgemm. */
static int sgolay_row(int p, int n, int row, double *out) {
  int m = n, nc = p + 1, mn = m < nc ? m : nc, info = 0, lwork = -1, rc = -1;
  double *C = malloc((size_t)m * nc * sizeof(double)), *s = malloc((size_t)mn * sizeof(double));
  double *U = malloc((size_t)m * mn * sizeof(double)), *VT = malloc((size_t)mn * nc * sizeof(double));
  double *VD = NULL, *Ut = NULL, *P = NULL, wq = 0.0;
  if (!C || !s || !U || !VT) goto done;
  for (int j = 0; j < nc; j++)
    for (int i = 0; i < m; i++) C[(size_t)j * m + i] = pow((double)(i + 1 - row), (double)j);
  dgesvd_("S", "S", &m, &nc, C, &m, s, U, &m, VT, &mn, &wq, &lwork, &info, 1, 1);
  lwork = (int)wq; if (lwork < 1) lwork = 1;
  {
    double *work = malloc((size_t)lwork * sizeof(double));
    if (!work) goto done;
    for (int j = 0; j < nc; j++)
      for (int i = 0; i < m; i++) C[(size_t)j * m + i] = pow((double)(i + 1 - row), (double)j);
    dgesvd_("S", "S", &m, &nc, C, &m, s, U, &m, VT, &mn, work, &lwork, &info, 1, 1);
    free(work);
  }
  if (info) goto done;
  double tol = (m > nc ? m : nc) * s[0] * DBL_EPSILON;
  if (tol == 0) tol = 1;
  int r = mn - 1;
  while (r >= 0 && s[r] < tol) r--;
  if (r < 0) { for (int i = 0; i < m; i++) out[i] = 0.0; rc = 0; goto done; }
  int rr = r + 1;
  VD = malloc((size_t)nc * rr * sizeof(double));         /* Vr * D: nc x rr, V = VT' */
  Ut = malloc((size_t)rr * m * sizeof(double));          /* Ur': rr x m */
  P = malloc((size_t)nc * m * sizeof(double));           /* pinv: nc x m */
  if (!VD || !Ut || !P) goto done;
  for (int k = 0; k < rr; k++) {
    double dk = 1.0 / s[k];
    for (int i = 0; i < nc; i++) VD[(size_t)k * nc + i] = dk * VT[(size_t)i * mn + k];
  }
  for (int i = 0; i < m; i++) for (int k = 0; k < rr; k++) Ut[(size_t)i * rr + k] = U[(size_t)k * m + i];
  if (nc == 1) {                                         /* xgemm: a_nr == 1 -> dgemv('T') */
    dgemv_("T", &rr, &m, &D1, Ut, &rr, VD, &I1, &D0, P, &I1, 1);
  } else {
    dgemm_("N", "N", &nc, &m, &rr, &D1, VD, &nc, Ut, &rr, &D0, P, &nc, 1, 1);
  }
  for (int i = 0; i < m; i++) out[i] = P[(size_t)i * nc];  /* row 1 */
  rc = 0;
done:
  free(C); free(s); free(U); free(VT); free(VD); free(Ut); free(P);
  return rc;
}

int on_sgolayfilt(const double *x, int len, int p, int n, double *y) {
  if (n % 2 != 1 || p < 0 || p >= n || len < n) return -1;
  int k = n / 2, rc = -1;
  double *F = calloc((size_t)n * n, sizeof(double));     /* F(r, c) at F[r * n + c] (row-major) */
  double *z = malloc((size_t)len * sizeof(double)), *si = calloc((size_t)n, sizeof(double));
  double *sub = malloc((size_t)(k > 0 ? k : 1) * n * sizeof(double)), *bb = malloc((size_t)n * sizeof(double));
  if (!F || !z || !si || !sub || !bb) goto done;
  for (int row = 1; row <= k + 1; row++)
    if (sgolay_row(p, n, row, F + (size_t)(row - 1) * n)) goto done;
  for (int r = k + 1; r < n; r++)                        /* F(k+2:n,:) = F(k:-1:1, n:-1:1) */
    for (int c = 0; c < n; c++) F[(size_t)r * n + c] = F[(size_t)(n - 1 - r) * n + (n - 1 - c)];
  /* z = filter(F(k+1, n:-1:1), 1, x), direct form II transposed as libinterp/corefcn/filter.cc */
  for (int j = 0; j < n; j++) bb[j] = F[(size_t)k * n + (n - 1 - j)];
  {
    int sl = n - 1;
    for (int i = 0; i < len; i++) {
      double xi = x[i];
      z[i] = si[0] + bb[0] * xi;
      if (sl > 0) {
        for (int j = 0; j < sl - 1; j++) si[j] = si[j + 1] + bb[j + 1] * xi;
        si[sl - 1] = bb[sl] * xi;
      }
    }
  }
  if (k > 0) {
    /* F(1:k,:) * x(1:n) */
    for (int r = 0; r < k; r++) for (int c = 0; c < n; c++) sub[(size_t)c * k + r] = F[(size_t)r * n + c];
    on_mv(sub, k, n, x, y);
    /* F(k+2:n,:) * x(len-n+1:len) */
    for (int r = 0; r < k; r++)
      for (int c = 0; c < n; c++) sub[(size_t)c * k + r] = F[(size_t)(k + 1 + r) * n + c];
    on_mv(sub, k, n, x + (len - n), y + (len - k));
  }
  for (int i = n - 1; i < len; i++) y[k + (i - (n - 1))] = z[i];   /* z(n:len) */
  rc = 0;
done:
  free(F); free(z); free(si); free(sub); free(bb);
  return rc;
}

/* ------------------------------------------------------------------ correlation */

/* xcorr(x, 'biased') of signal-1.4.5 for a real vector, lags 0..n-1:
 *   post = fft(postpad(x, M)); cor = ifft(post .* conj(post)); R = real(cor) ./ n
 * fft: FFTW r2c (out of place) + conjugate fill; the product is real, so Octave narrows it and
 * ifft runs an in-place complex backward transform, then divides by M. */
/* speed: FFTW plans are built once per transform size M and reused (the stitch calls this ~3,000 times per star
 * for a handful of sizes; planning was ~90 % of its cost). Buffers stay malloc'd exactly as before and are kept
 * with the plan, so FFTW_ESTIMATE sees the same sizes and alignment class and picks the same algorithm; executing
 * a stored plan on its own arrays gives the same doubles as planning afresh. Not thread-safe (one star per process). */
typedef struct { int M; double *in; fftw_complex *sp, *z; fftw_plan pf, pb; } xc_cache_t;
static xc_cache_t xc_cache[8];
static int xc_ncache;
static xc_cache_t *xc_get(int M) {
  for (int i = 0; i < xc_ncache; i++) if (xc_cache[i].M == M) return &xc_cache[i];
  xc_cache_t c = {0};
  c.M = M;
  c.in = malloc((size_t)M * sizeof(double));
  c.sp = malloc((size_t)M * sizeof(fftw_complex));
  c.z = malloc((size_t)M * sizeof(fftw_complex));
  if (!c.in || !c.sp || !c.z) { free(c.in); free(c.sp); free(c.z); return NULL; }
  int fl = FFTW_ESTIMATE;
  if (((uintptr_t)c.in & 0xF) || ((uintptr_t)c.sp & 0xF)) fl |= FFTW_UNALIGNED;
  c.pf = fftw_plan_many_dft_r2c(1, &M, 1, c.in, NULL, 1, M, c.sp, NULL, 1, M, fl);
  fl = FFTW_ESTIMATE;
  if ((uintptr_t)c.z & 0xF) fl |= FFTW_UNALIGNED;
  c.pb = fftw_plan_many_dft(1, &M, 1, c.z, NULL, 1, M, c.z, NULL, 1, M, FFTW_BACKWARD, fl);
  if (!c.pf || !c.pb) {
    if (c.pf) fftw_destroy_plan(c.pf);
    if (c.pb) fftw_destroy_plan(c.pb);
    free(c.in); free(c.sp); free(c.z); return NULL;
  }
  if (xc_ncache == (int)(sizeof xc_cache / sizeof xc_cache[0])) {   /* full: drop the oldest */
    xc_cache_t *o = &xc_cache[0];
    fftw_destroy_plan(o->pf); fftw_destroy_plan(o->pb); free(o->in); free(o->sp); free(o->z);
    memmove(xc_cache, xc_cache + 1, (size_t)(xc_ncache - 1) * sizeof xc_cache[0]);
    xc_ncache--;
  }
  xc_cache[xc_ncache] = c;
  return &xc_cache[xc_ncache++];
}

int on_xcorr_biased_pos(const double *x, int n, double *r) {
  if (n < 1) return -1;
  int M = 1;
  while (M < 2 * n - 1) M <<= 1;
  xc_cache_t *c = xc_get(M);
  if (!c) return -1;
  double *in = c->in;
  fftw_complex *sp = c->sp, *z = c->z;
  memcpy(in, x, (size_t)n * sizeof(double));
  memset(in + n, 0, (size_t)(M - n) * sizeof(double));   /* postpad */
  fftw_execute(c->pf);
  for (int j = M / 2 + 1; j < M; j++) sp[j] = conj(sp[M - j]);
  for (int j = 0; j < M; j++) {
    double a = creal(sp[j]), b = cimag(sp[j]);
    z[j] = a * a - b * (-b);                             /* (a+bi)(a-bi), imaginary part exactly 0 */
  }
  fftw_execute(c->pb);
  for (int l = 0; l < n; l++) r[l] = (creal(z[l]) / M) / n;
  return 0;
}

/* ------------------------------------------------------------------ Burg AR (autoregressburg_modified.m) */

/* speed: E only (the gap filler uses nothing else). Same operations, in the same order, for E as on_burg; the
 * AR/reflection recursion and the error update after the last order (neither feeds E) are skipped, and the four
 * scratch vectors are reused across calls. Not thread-safe (one star per process). */
int on_burg_energy(const double *x, int n, int p, double *E) {
  static double *buf;
  static size_t cap;
  if (n < 1 || p < 0 || p >= n) return -1;
  if ((size_t)4 * n > cap) {
    double *b = realloc(buf, (size_t)4 * n * sizeof(double));
    if (!b) return -1;
    buf = b; cap = (size_t)4 * n;
  }
  double *ef = buf, *eb = buf + n, *t1 = buf + 2 * (size_t)n, *t2 = buf + 3 * (size_t)n;
  memcpy(ef, x, (size_t)n * sizeof(double));
  memcpy(eb, x, (size_t)n * sizeof(double));
  E[0] = on_dot_same(x, n) / n;
  int len = n;
  for (int m = 1; m <= p; m++) {
    int L = len - 1;
    const double *efp = ef + 1, *ebp = eb;
    for (int i = 0; i < L; i++) t1[i] = -2. * ebp[i];
    double num = L == 1 ? t1[0] * efp[0] : ddot_(&L, t1, &I1, efp, &I1);
    double den = on_dot_same(efp, L) + on_dot_same(ebp, L);
    double km = num / den;
    if (m < p) {
      for (int i = 0; i < L; i++) t1[i] = efp[i] + km * ebp[i];
      for (int i = 0; i < L; i++) t2[i] = ebp[i] + km * efp[i];
      double *u = ef; ef = t1; t1 = u; u = eb; eb = t2; t2 = u;
      len = L;
    }
    E[m] = (1 - km * km) * E[m - 1];
  }
  return 0;
}

int on_burg(const double *x, int n, int p, double *a, double *E, double *k) {
  if (n < 1 || p < 0 || p >= n) return -1;
  double *ef = malloc((size_t)n * sizeof(double)), *eb = malloc((size_t)n * sizeof(double));
  double *t1 = malloc((size_t)n * sizeof(double)), *t2 = malloc((size_t)n * sizeof(double));
  double *ao = malloc((size_t)(p + 1) * sizeof(double));
  if (!ef || !eb || !t1 || !t2 || !ao) { free(ef); free(eb); free(t1); free(t2); free(ao); return -1; }
  memcpy(ef, x, (size_t)n * sizeof(double));
  memcpy(eb, x, (size_t)n * sizeof(double));
  E[0] = on_dot_same(x, n) / n;                          /* x'*x./N */
  a[0] = 1.0;
  int len = n;
  for (int m = 1; m <= p; m++) {
    int L = len - 1;
    const double *efp = ef + 1, *ebp = eb;               /* ef(2:end), eb(1:end-1) */
    for (int i = 0; i < L; i++) t1[i] = -2. * ebp[i];    /* -2.*ebp' */
    double num = L == 1 ? t1[0] * efp[0] : ddot_(&L, t1, &I1, efp, &I1);
    double den = on_dot_same(efp, L) + on_dot_same(ebp, L);
    double km = num / den;
    k[m - 1] = km;
    for (int i = 0; i < L; i++) t1[i] = efp[i] + km * ebp[i];   /* ef = efp + k*ebp  */
    for (int i = 0; i < L; i++) t2[i] = ebp[i] + km * efp[i];   /* eb = ebp + k'*efp */
    { double *u = ef; ef = t1; t1 = u; u = eb; eb = t2; t2 = u; }   /* speed: swap, not copy (same values) */
    len = L;
    memcpy(ao, a, (size_t)m * sizeof(double));           /* a = [a;0] + k*[0;flipud(a)] */
    a[0] = ao[0] + km * 0.0;
    for (int j = 1; j < m; j++) a[j] = ao[j] + km * ao[m - j];
    a[m] = 0.0 + km * ao[0];
    E[m] = (1 - km * km) * E[m - 1];
  }
  free(ef); free(eb); free(t1); free(t2); free(ao);
  return 0;
}
