/* gapfill.c - C port of NASA's TPS short-gap filling. See gapfill.h. Each function names the
 * m-file it mirrors; comments quote the MATLAB where the operation order matters. */
#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "gapfill.h"
#include "octnum.h"

#define EPS DBL_EPSILON
#define TRY(x) do { if ((x) != 0) { rc = -1; goto done; } } while (0)
#define ALLOC(p, n) do { (p) = calloc((size_t)((n) > 0 ? (n) : 1), sizeof *(p)); if (!(p)) { rc = -1; goto done; } } while (0)

/* ------------------------------------------------------------------ int vectors / sets */

void gf_iv_free(gf_ivec *a) { if (a) { free(a->v); a->v = NULL; a->n = a->cap = 0; } }

static int iv_reserve(gf_ivec *a, int cap) {
  if (cap <= a->cap) return 0;
  int c = a->cap ? a->cap : 16;
  while (c < cap) c *= 2;
  int *v = realloc(a->v, (size_t)c * sizeof(int));
  if (!v) return -1;
  a->v = v; a->cap = c;
  return 0;
}
static int iv_push(gf_ivec *a, int x) {
  if (iv_reserve(a, a->n + 1)) return -1;
  a->v[a->n++] = x;
  return 0;
}
static int iv_set(gf_ivec *a, const int *x, int n) {
  if (iv_reserve(a, n)) return -1;
  if (n) memcpy(a->v, x, (size_t)n * sizeof(int));
  a->n = n;
  return 0;
}
static int cmp_int(const void *a, const void *b) { int x = *(const int *)a, y = *(const int *)b; return (x > y) - (x < y); }
static void iv_sort_unique(gf_ivec *a) {
  if (a->n < 2) return;
  qsort(a->v, (size_t)a->n, sizeof(int), cmp_int);
  int k = 1;
  for (int i = 1; i < a->n; i++) if (a->v[i] != a->v[k - 1]) a->v[k++] = a->v[i];
  a->n = k;
}
/* mask[x - 1] for x in a (values outside 1..n ignored) */
static void iv_to_mask(const int *a, int na, unsigned char *mask, int n, unsigned char val) {
  for (int i = 0; i < na; i++) if (a[i] >= 1 && a[i] <= n) mask[a[i] - 1] = val;
}
static int mask_to_iv(const unsigned char *mask, int n, gf_ivec *out) {
  out->n = 0;
  for (int i = 0; i < n; i++) if (mask[i] && iv_push(out, i + 1)) return -1;
  return 0;
}

/* ------------------------------------------------------------------ small statistics helpers */

static double vmin_nan(const double *x, int n) {     /* min(x): NaN ignored, NaN if all NaN */
  double m = NAN;
  for (int i = 0; i < n; i++) if (!isnan(x[i]) && (isnan(m) || x[i] < m)) m = x[i];
  return m;
}
static int argmin_first(const double *x, int n) {   /* [~, i] = min(x), 0-based, NaN ignored */
  int b = -1;
  for (int i = 0; i < n; i++) if (!isnan(x[i]) && (b < 0 || x[i] < x[b])) b = i;
  return b < 0 ? 0 : b;
}
static double max_nan(double a, double b) {          /* max(a, b) for scalars, NaN ignored */
  if (isnan(a)) return b;
  if (isnan(b)) return a;
  return a >= b ? a : b;
}
/* elementwise square as Octave: x .^ 2 is x * x for arrays, std::pow for a 1x1 value */
static double sq_el(double x, int numel) { return numel == 1 ? pow(x, 2.0) : x * x; }

/* ------------------------------------------------------------------ robustfit (our stand-in, bisquare) */

static double bisq(double u) { double v = 1 - u * u; return (fabs(u) < 1 ? 1.0 : 0.0) * (v * v); }

/* madsigma: rs = sort(abs(r)); median(rs(max(1,p):end)) / 0.6745 */
static double madsigma(const double *r, int n, int p, double *work) {
  int s0 = (p > 1 ? p : 1) - 1, L = n - s0, nan = 0;
  for (int i = 0; i < n; i++) { work[i] = fabs(r[i]); nan = nan || isnan(work[i]); }
  /* speed: the median of the sorted suffix rs(s0+1:end) is the order statistic(s) s0+k (and s0+k+1) of |r|:
     selection gives the same values with no sort (|r| has no -0). NaN sorts last, so it is always in the
     suffix and the old path returned NaN: same here. */
  if (L <= 0 || nan) return NAN / 0.6745;
  if (L == 1) return on_select(work, n, n - 1) / 0.6745;
  int k = (L + 1) / 2;
  double m = on_select(work, n, s0 + k - 1);
  if (L % 2 == 0) { double h = work[s0 + k]; for (int i = s0 + k + 1; i < n; i++) if (work[i] < h) h = work[i]; m += (h - m) / 2; }
  return m / 0.6745;
}

/* b(perm(1:r)) = R(1:r,1:r) \ (Q(:,1:r)' * y) with tol = |R(1)| * maxdim * eps; returns rank */
static int qr_solve_rank(const double *X, int n, int p, const double *y, double *b, on_qr_t *keep, int maxdim) {
  on_qr_t qr;
  if (on_qr_econ(X, n, p, 1, 1, &qr)) return -1;
  double tol = fabs(qr.R[0]) * maxdim * EPS;
  int r = 0;
  for (int j = 0; j < p; j++) if (fabs(qr.R[(size_t)j * p + j]) > tol) r++;
  for (int j = 0; j < p; j++) b[j] = 0.0;
  if (r > 0) {
    double *qty = malloc((size_t)r * sizeof(double)), *Rs = malloc((size_t)r * r * sizeof(double));
    if (!qty || !Rs) { free(qty); free(Rs); on_qr_free(&qr); return -1; }
    on_mtv(qr.Q, n, r, y, qty);
    for (int j = 0; j < r; j++) for (int i = 0; i < r; i++) Rs[(size_t)j * r + i] = qr.R[(size_t)j * p + i];
    int e = on_mldivide(Rs, r, qty, 1, NULL);
    for (int j = 0; j < r && !e; j++) b[qr.perm[j]] = qty[j];
    free(qty); free(Rs);
    if (e) { on_qr_free(&qr); return -1; }
  }
  if (keep) *keep = qr; else on_qr_free(&qr);
  return r;
}

/* [b, stats] = robustfit(X, y) with X = n x k (no constant column), bisquare, tune 4.685.
 * Returns b (k + 1 values, constant first) and stats.s. Rows with NaN are dropped first. */
int gf_robustfit(const double *Xin, int n0, int k, const double *y0, double *b, double *s_out) {
  const double tune = 4.685, D = sqrt(EPS);
  int rc = 0, p = k + 1, n = 0;
  double *X = NULL, *y = NULL, *E = NULL, *h = NULL, *adj = NULL, *r = NULL, *w = NULL, *b0 = NULL;
  double *xw = NULL, *yw = NULL, *work = NULL, *Xp = NULL, *Rs = NULL;
  on_qr_t qr;
  memset(&qr, 0, sizeof qr);
  ALLOC(X, (size_t)n0 * p); ALLOC(y, n0);
  for (int i = 0; i < n0; i++) {
    int ok = !isnan(y0[i]);
    for (int j = 0; j < k && ok; j++) ok = !isnan(Xin[(size_t)j * n0 + i]);
