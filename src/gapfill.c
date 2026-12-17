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
    if (!ok) continue;
    y[n] = y0[i];
    n++;
  }
  for (int i = 0, m = 0; i < n0; i++) {               /* X = [ones X] over kept rows */
    int ok = !isnan(y0[i]);
    for (int j = 0; j < k && ok; j++) ok = !isnan(Xin[(size_t)j * n0 + i]);
    if (!ok) continue;
    X[m] = 1.0;
    for (int j = 0; j < k; j++) X[(size_t)(j + 1) * n + m] = Xin[(size_t)j * n0 + i];
    m++;
  }
  if (n <= p) { rc = -2; goto done; }                 /* stats:robustfit:NotEnoughData */
  ALLOC(E, (size_t)n * p); ALLOC(h, n); ALLOC(adj, n); ALLOC(r, n); ALLOC(w, n); ALLOC(b0, p);
  ALLOC(xw, (size_t)n * p); ALLOC(yw, n); ALLOC(work, n); ALLOC(Xp, (size_t)n * p); ALLOC(Rs, (size_t)p * p);
  int xrank = qr_solve_rank(X, n, p, y, b, &qr, n > p ? n : p);
  if (xrank <= 0) { rc = -3; goto done; }             /* rank zero or failure */
  /* E = X(:, perm(1:xrank)) / R(1:xrank, 1:xrank);  h = min(.9999, sum(E.*E, 2)) */
  for (int j = 0; j < xrank; j++) memcpy(Xp + (size_t)j * n, X + (size_t)qr.perm[j] * n, (size_t)n * sizeof(double));
  for (int j = 0; j < xrank; j++) for (int i = 0; i < xrank; i++) Rs[(size_t)j * xrank + i] = qr.R[(size_t)j * p + i];
  TRY(on_mrdivide(Xp, n, xrank, Rs, E));
  for (int i = 0; i < n; i++) {
    double s = 0.0;
    for (int j = 0; j < xrank; j++) { double e = E[(size_t)j * n + i]; s += e * e; }
    h[i] = s < 0.9999 ? s : 0.9999;                    /* min(0.9999, s), NaN ignored */
    adj[i] = 1 / sqrt(1 - h[i]);
  }
  int dfe = n - xrank;
  on_mv(X, n, p, b, r);
  for (int i = 0; i < n; i++) r[i] = y[i] - r[i];
  double ols_s = on_norm2(r, n) / sqrt((double)dfe);
  int iter = 0, wxrank = xrank;
  for (int j = 0; j < p; j++) b0[j] = 0.0;
  for (int i = 0; i < n; i++) w[i] = 1.0;
  for (;;) {
    int go = iter == 0;
    if (!go) for (int j = 0; j < p && !go; j++) go = fabs(b[j] - b0[j]) > D * max_nan(fabs(b[j]), fabs(b0[j]));
    if (!go || iter >= 50) break;
    iter++;
    if (iter == 1) {                                     /* speed: r = y - X*b from just above, b unchanged */
      for (int i = 0; i < n; i++) r[i] = r[i] * adj[i];
    } else {
      on_mv(X, n, p, b, r);
      for (int i = 0; i < n; i++) r[i] = (y[i] - r[i]) * adj[i];     /* radj = r .* adjfactor */
    }
    double s = madsigma(r, n, wxrank, work);
    if (s == 0) s = 1;
    double st = s * tune;
    for (int i = 0; i < n; i++) w[i] = bisq(r[i] / st);
    memcpy(b0, b, (size_t)p * sizeof(double));
    /* wfit: sw = sqrt(w); yw = y .* sw; xw = x .* sw */
    for (int i = 0; i < n; i++) { double sw = sqrt(w[i]); yw[i] = y[i] * sw; for (int j = 0; j < p; j++) xw[(size_t)j * n + i] = X[(size_t)j * n + i] * sw; }
    wxrank = qr_solve_rank(xw, n, p, yw, b, NULL, n > p ? n : p);
    if (wxrank < 0) { rc = -1; goto done; }
  }
  /* stats.s */
  on_mv(X, n, p, b, r);
  for (int i = 0; i < n; i++) r[i] = (y[i] - r[i]) * adj[i];
  double mad_s = madsigma(r, n, xrank, work);
  double sig = max_nan(mad_s, EPS), st = sig * tune;
  /* robust_sigma */
  double sum_d = 0.0, m2 = 0.0;
  double *dphi = work;                                /* reuse */
  for (int i = 0; i < n; i++) {
    double u = r[i] / st, phi = u * bisq(u);
    double up = u + 0.0001, um = u - 0.0001;
    dphi[i] = (up * bisq(up) - um * bisq(um)) / (2 * 0.0001);
    sum_d += dphi[i];
    m2 += (1 - h[i]) * (phi * phi);
  }
  double m1 = sum_d / n;
  m2 = m2 / (n - xrank);
  double K = 1 + ((double)xrank / n) * on_var(dphi, n) / pow(m1, 2.0);
  double robust_s = K * sqrt(m2) * st / fabs(m1);
  double xr2 = pow((double)xrank, 2.0);
  *s_out = max_nan(robust_s, sqrt((pow(ols_s, 2.0) * xr2 + pow(robust_s, 2.0) * n) / (xr2 + n)));
done:
  free(X); free(y); free(E); free(h); free(adj); free(r); free(w); free(b0); free(xw); free(yw); free(work);
  free(Xp); free(Rs);
  on_qr_free(&qr);
  return rc;
}

/* ------------------------------------------------------------------ piecewise_robustfit_timeseries */

/* robust_poly_fit_chunk: polyFit (len L), fittedPolyOrder, minAIC */
static int robust_poly_fit_chunk(const double *ts, const unsigned char *gaps, int L, double madX, double maxOrder,
                                 double *fit, int *order_out, double *minAIC_out) {
  int rc = 0, ngap = 0, nf = 0;
  double *tmp = NULL, *dev = NULL, *D = NULL, *Xs = NULL, *ys = NULL, **coef = NULL;
  int *idx = NULL, P = 0;
  int fitted = 0;
  double minAIC = 1e16;
  int have_fit = 0;
  for (int i = 0; i < L; i++) ngap += gaps[i] != 0;
  if (L - ngap < 2) { memcpy(fit, ts, (size_t)L * sizeof(double)); goto out; }
  ALLOC(tmp, L); ALLOC(dev, L); ALLOC(idx, L);
  {
    int m = 0;
    for (int i = 0; i < L; i++) if (!gaps[i]) tmp[m++] = ts[i];
    double med = on_median(tmp, m);
    for (int i = 0; i < L; i++) dev[i] = fabs(ts[i] - med);
    double mad = on_median(dev, L);
    for (int i = 0; i < L; i++) if (dev[i] <= madX * mad && !gaps[i]) idx[nf++] = i;   /* setdiff(find(..), gaps) */
  }
  if (nf < 2) { memcpy(fit, ts, (size_t)L * sizeof(double)); goto out; }
  P = (int)(maxOrder < nf - 2 ? maxOrder : nf - 2);
  ALLOC(D, (size_t)L * (P + 1));
  for (int j = 0; j <= P; j++)                         /* (x/L) .^ j, x = 1..L */
    for (int i = 0; i < L; i++) D[(size_t)j * L + i] = pow((double)(i + 1) / L, (double)j);
  ALLOC(ys, nf);
  for (int i = 0; i < nf; i++) ys[i] = ts[idx[i]];
  if (on_var(ys, nf) < 1e-9) {                         /* polyfit((1:nf)', y, 0) */
    double *xx = malloc((size_t)nf * sizeof(double)), c;
    on_polyfit_s S;
    if (!xx) { rc = -1; goto done; }
    for (int i = 0; i < nf; i++) xx[i] = i + 1;
    int e = on_polyfit(xx, ys, nf, 0, 0, &c, &S);
    free(xx); on_polyfit_free(&S);
    if (e) { rc = -1; goto done; }
    for (int i = 0; i < L; i++) fit[i] = D[i] * c;
    goto out;
  }
  ALLOC(coef, P + 1);
  ALLOC(Xs, (size_t)nf * (P > 0 ? P : 1));
  for (int j = 0; j <= P && j <= fitted + 2; j++) {
    /* robustfit(designMatrix(indexForFit, 2:j+1), y) */
    for (int c = 0; c < j; c++) for (int i = 0; i < nf; i++) Xs[(size_t)c * nf + i] = D[(size_t)(c + 1) * L + idx[i]];
    coef[j] = malloc((size_t)(j + 1) * sizeof(double));
    if (!coef[j]) { rc = -1; goto done; }
    double s;
    if (gf_robustfit(Xs, nf, j, ys, coef[j], &s)) { rc = -1; goto done; }
    int K = j + 1;
    double aic = 2 * K + 0.5 * nf * log(s) + 2 * K * (K + 1) / (double)(nf - K - 1);
    if (aic < minAIC) { minAIC = aic; fitted = j; }
    if (j == fitted + 2) {                             /* designMatrix(:,1:f+1) * coeffs{f+1} */
      on_mv(D, L, fitted + 1, coef[fitted], fit);
      have_fit = 1;
    }
  }
  if (!have_fit) {                                     /* designMatrix(:,1) * robustPolyCoeffs{1} */
    for (int i = 0; i < L; i++) fit[i] = D[i] * coef[0][0];
    minAIC = 0;
  }
out:
  *order_out = fitted;
  *minAIC_out = minAIC;
done:
  if (coef) for (int j = 0; j <= P; j++) free(coef[j]);
  free(coef); free(tmp); free(dev); free(D); free(Xs); free(ys); free(idx);
  return rc;
}

/* generate_timeseries_chunks: chunk [start, end] (1-based) and pads */
static int generate_chunks(const unsigned char *gaps, int n, int chunk, double offset, int **cs, int **ce, int **p1,
                           int **p2, int *nch) {
  int numChunks = n / chunk, rem = n - numChunks * chunk;
  int first = chunk + (int)ceil(rem / 2.0);
  if (offset != 0) { numChunks += 1; first -= (int)floor(offset * chunk); }
  *cs = calloc((size_t)numChunks + 1, sizeof(int)); *ce = calloc((size_t)numChunks + 1, sizeof(int));
  *p1 = calloc((size_t)numChunks + 1, sizeof(int)); *p2 = calloc((size_t)numChunks + 1, sizeof(int));
  if (!*cs || !*ce || !*p1 || !*p2) return -1;
  int navail = 0;
  for (int i = 0; i < n; i++) navail += !gaps[i];
  for (int c = 1; c <= numChunks; c++) {
    int start = 1 + (c > 1) * first + (c - 2 > 0 ? c - 2 : 0) * chunk;
    int end = (c < numChunks) * (first + (c - 1) * chunk) + (c == numChunks) * n;
    int ngap = 0;
    for (int i = start; i <= end; i++) ngap += gaps[i - 1] != 0;
    (*cs)[c - 1] = start; (*ce)[c - 1] = end;
    if (gaps[start - 1] && start != 1) {
      int nleft = 0;
      for (int i = 1; i < start; i++) nleft += !gaps[i - 1];
      if (nleft) {
        int want = nleft - (nleft < ngap ? nleft : ngap) + 1, cnt = 0, li = 0;  /* leftIndex(end-min+1) */
        for (int i = 1; i < start; i++) if (!gaps[i - 1] && ++cnt == want) { li = i; break; }
        (*cs)[c - 1] = li; (*p1)[c - 1] = start - li;
      }
    }
    if (gaps[end - 1] && end != n) {
      int nright = 0;
      for (int i = end + 1; i <= n; i++) nright += !gaps[i - 1];
      if (nright) {
        int want = nright < ngap ? nright : ngap, cnt = 0, ri = 0;
        for (int i = end + 1; i <= n; i++) if (!gaps[i - 1] && ++cnt == want) { ri = i; break; }
        (*ce)[c - 1] = ri; (*p2)[c - 1] = ri - end;
      }
    }
  }
  *nch = numChunks;
  return 0;
}

static int fit_chunks(const double *ts, const unsigned char *gaps, int n, int chunk, double madX, double maxOrder,
                      double offset, double *fits, int *maxorder) {
  int *cs = NULL, *ce = NULL, *p1 = NULL, *p2 = NULL, nch = 0, rc = 0, pos = 0;
  double *f = NULL;
  *maxorder = -1;
  TRY(generate_chunks(gaps, n, chunk, offset, &cs, &ce, &p1, &p2, &nch));
  ALLOC(f, n);
  for (int c = 0; c < nch; c++) {
    int L = ce[c] - cs[c] + 1, ord;
    double aic;
    if (L > n) { rc = -1; goto done; }
    TRY(robust_poly_fit_chunk(ts + cs[c] - 1, gaps + cs[c] - 1, L, madX, maxOrder, f, &ord, &aic));
    int keep = L - p1[c] - p2[c];
    if (keep < 0 || pos + keep > n) { rc = -1; goto done; }
    memcpy(fits + pos, f + p1[c], (size_t)keep * sizeof(double));
    pos += keep;
    if (ord > *maxorder) *maxorder = ord;
  }
  if (pos != n) rc = -1;                               /* vertcat must give n values */
done:
  free(cs); free(ce); free(p1); free(p2); free(f);
  return rc;
}

int gf_piecewise_robustfit(const double *ts_in, int n, double chunkIn, double madX, double maxOrder,
                           const unsigned char *gaps, double *out) {
  int rc = 0, navail = 0;
  double *ts = NULL, *pf = NULL, *pfs = NULL, *xa = NULL, *ya = NULL, *xg = NULL, *yg = NULL, *tr = NULL;
  for (int i = 0; i < n; i++) navail += !gaps[i];
  if (navail < 2) { memcpy(out, ts_in, (size_t)n * sizeof(double)); return 0; }
  int chunk = (int)round(chunkIn);
  if (n < 11) {
    int ord; double aic;
    return robust_poly_fit_chunk(ts_in, gaps, n, madX, maxOrder, out, &ord, &aic);
  }
  int numChunks = n / chunk;
  if (chunk < 5) chunk = 5;
  if (chunk > n) { chunk = n; numChunks = 1; }
  if (numChunks == 1) chunk = n;
  ALLOC(ts, n); ALLOC(pf, n); ALLOC(pfs, n); ALLOC(tr, n);
  memcpy(ts, ts_in, (size_t)n * sizeof(double));
  int o1, o2;
  TRY(fit_chunks(ts, gaps, n, chunk, madX, maxOrder, 0, pf, &o1));
  TRY(fit_chunks(ts, gaps, n, chunk, madX, maxOrder, 0.5, pfs, &o2));
  int ng = n - navail;
  if (ng > 0) {                                        /* spline-fill the gaps of ts and both fits */
    ALLOC(xa, navail); ALLOC(ya, navail); ALLOC(xg, ng); ALLOC(yg, ng);
    for (int i = 0, a = 0, g = 0; i < n; i++) { if (gaps[i]) xg[g++] = i + 1; else xa[a++] = i + 1; }
    double *arr[3] = {ts, pf, pfs};
    for (int t = 0; t < 3; t++) {
      for (int i = 0, a = 0; i < n; i++) if (!gaps[i]) ya[a++] = arr[t][i];
      TRY(on_interp1_spline_extrap(xa, ya, navail, xg, ng, yg));
      for (int i = 0, g = 0; i < n; i++) if (gaps[i]) arr[t][i] = yg[g++];
    }
  }
  for (int i = 0; i < n; i++) {
    double r1 = fabs(ts[i] - pf[i]), r2 = fabs(ts[i] - pfs[i]);
    double a1 = r1 * r1, a2 = r2 * r2;
    double t1 = a2 / ((a1 + a2)), t2 = a1 / ((a1 + a2));
    if (isnan(t1)) t1 = 0.5;
    if (isnan(t2)) t2 = 0.5;
    tr[i] = pf[i] * t1 + pfs[i] * t2;
  }
  int sgOrder = o1 > o2 ? o1 : o2, sgWin = chunk / 2;
  if (sgWin % 2 == 0) sgWin += 1;
  if (sgOrder > sgWin - 2) sgOrder = sgWin - 2;
  TRY(on_sgolayfilt(tr, n, sgOrder, sgWin, out));
done:
  free(ts); free(pf); free(pfs); free(xa); free(ya); free(xg); free(yg); free(tr);
  return rc;
}

/* ------------------------------------------------------------------ giant transits */

/* find_datagap_locations on a mask: run starts/ends (1-based) */
static int runs_of(const unsigned char *m, int n, gf_ivec *st, gf_ivec *en) {
  st->n = en->n = 0;
  for (int i = 0; i < n;) {
    if (!m[i]) { i++; continue; }
    int j = i;
    while (j + 1 < n && m[j + 1]) j++;
    if (iv_push(st, i + 1) || iv_push(en, j + 1)) return -1;
    i = j + 1;
  }
  return 0;
}

/* isolate_giant_transits (long cadence: pad 2). Fills gt mask (n), returns mad. */
static int isolate_giant_transits(const double *ts, int n, double madX, double madXScale, double maxOrder,
                                  double chunkLen, const unsigned char *gaps, double *trend, int *have_trend,
                                  unsigned char *gt, int *n_gt, double *mad_out) {
  int rc = 0;
  double *res = NULL, *tmp = NULL;
  gf_ivec st = {0}, en = {0};
  ALLOC(res, n); ALLOC(tmp, n);
  if (!*have_trend) {
    TRY(gf_piecewise_robustfit(ts, n, chunkLen, madX, maxOrder, gaps, trend));
    *have_trend = 1;
  }
  for (int i = 0; i < n; i++) res[i] = ts[i] - trend[i];
  int m = 0;
  for (int i = 0; i < n; i++) if (!gaps[i]) tmp[m++] = res[i];
  double med = on_median(tmp, m);
  /* right side: residual > med */
  m = 0;
  for (int i = 0; i < n; i++) if (res[i] > med && !gaps[i]) tmp[m++] = res[i];
  double medR = on_median(tmp, m);
  m = 0;
  for (int i = 0; i < n; i++) if (res[i] > med) tmp[m++] = fabs(res[i] - medR);
  double mad = on_median(tmp, m);
  if (madXScale != 1) {
    madXScale = mad / madXScale;
    if (madXScale > 1) madXScale = 1;
    if (madXScale < 0.5) madXScale = 0.5;
  }
  double thr = -madX * madXScale * mad;
  memset(gt, 0, (size_t)n);
  int nout = 0;
  for (int i = 0; i < n; i++) if (res[i] < med && (res[i] - med) < thr) { gt[i] = 1; nout++; }
  if (nout > 1) {
    TRY(runs_of(gt, n, &st, &en));
    for (int k = 0; k < st.n; k++) {
      int nvalid = 0;
      for (int i = st.v[k]; i <= en.v[k]; i++) nvalid += !gaps[i - 1];
      int a = st.v[k], b = en.v[k];
      if (nvalid > 1) { a -= 2; b += 2; if (a < 1) a = 1; if (b > n) b = n; }
      for (int i = a; i <= b; i++) gt[i - 1] = 1;
    }
  }
  int c = 0;
  for (int i = 0; i < n; i++) c += gt[i];
  *n_gt = c;
  *mad_out = mad;
done:
  free(res); free(tmp); gf_iv_free(&st); gf_iv_free(&en);
  return rc;
}

int gf_identify_giant_transits(const double *ts_in, const unsigned char *gaps_in, int n, const gf_params *p,
                               double maxDutyCycle, const double *trend_in, gf_ivec *gtv, gf_ivec *normal,
                               double *trend_out, int *trend_valid) {
  int rc = 0;
  double *ts = NULL, *x = NULL, *y = NULL, *steps = NULL, *tsi = NULL, *sub = NULL, *subtr = NULL;
  unsigned char *gaps = NULL, *gt = NULL, *gt2 = NULL, *subg = NULL;
  int *nidx = NULL;
  gf_ivec st = {0}, en = {0};
  gtv->n = normal->n = 0;
  *trend_valid = 0;
  ALLOC(ts, n); ALLOC(gaps, n); ALLOC(gt, n); ALLOC(gt2, n); ALLOC(tsi, n); ALLOC(steps, n); ALLOC(nidx, n);
  memcpy(ts, ts_in, (size_t)n * sizeof(double));
  memcpy(gaps, gaps_in, (size_t)n);
  for (int i = 0; i < n; i++) if (isnan(ts[i])) { gaps[i] = 1; ts[i] = 0; }
  if (maxDutyCycle < 0) maxDutyCycle = 1;
  double cad = p->cadenceDurationInMinutes;
  int maxGT = (int)trunc(p->maxGiantTransitDurationInHours * 60 / cad);
  double chunkLen = trunc(p->giantTransitPolyFitChunkLengthInHours * 60 / cad);
  int navail = 0;
  for (int i = 0; i < n; i++) navail += !gaps[i];
  if (navail < 4) {
    for (int i = 0; i < n; i++) if (!gaps[i]) TRY(iv_push(normal, i + 1));
    goto done;
  }
  ALLOC(x, navail); ALLOC(y, navail);
  for (int i = 0, a = 0; i < n; i++) if (!gaps[i]) { x[a] = i + 1; y[a] = ts[i]; a++; }
  for (int i = 0; i < n; i++) steps[i] = i + 1;
  int anygap = navail < n;
  if (anygap) {
    if (gaps[0] || gaps[n - 1]) on_interp1_linear(x, y, navail, steps, n, on_median(y, navail), tsi);
    else on_interp1_linear(x, y, navail, steps, n, NAN, tsi);
  } else memcpy(tsi, ts, (size_t)n * sizeof(double));
  int have_trend = trend_in != NULL;
  if (have_trend) memcpy(trend_out, trend_in, (size_t)n * sizeof(double));
  double duty = 2, mad1;
  int ngt;
  while (duty > maxDutyCycle && chunkLen > p->maxDetrendPolyOrder + 1) {
    TRY(isolate_giant_transits(tsi, n, p->madXFactor, 1, p->maxDetrendPolyOrder, chunkLen, gaps, trend_out,
                               &have_trend, gt, &ngt, &mad1));
    int nnorm = n - ngt;
    if (ngt > 0 && nnorm > 0) {
      int m = 0;
      for (int i = 0; i < n; i++) if (!gt[i]) nidx[m++] = i + 1;
      free(sub); free(subtr); free(subg);
      sub = malloc((size_t)m * sizeof(double)); subtr = malloc((size_t)m * sizeof(double)); subg = malloc((size_t)m);
      if (!sub || !subtr || !subg) { rc = -1; goto done; }
      for (int k = 0; k < m; k++) { sub[k] = tsi[nidx[k] - 1]; subg[k] = gaps[nidx[k] - 1]; subtr[k] = trend_out[nidx[k] - 1]; }
      int ht2 = 1, ngt2;
      double mad2;
      TRY(isolate_giant_transits(sub, m, p->madXFactor, mad1, p->maxDetrendPolyOrder, chunkLen, subg, subtr, &ht2,
                                 gt2, &ngt2, &mad2));
      for (int k = 0; k < m; k++) if (gt2[k]) gt[nidx[k] - 1] = 1;  /* sort([gt; idxNormal(gt2)]) */
      TRY(runs_of(gt, n, &st, &en));
      on_interp1_linear(x, y, navail, steps, n, NAN, tsi); /* timeSeries = interp1(avail, ts, timeSteps) */
      for (int k = 0; k < st.n; k++)
        if (en.v[k] - st.v[k] + 1 > maxGT)
          for (int i = st.v[k] + maxGT; i <= en.v[k]; i++) gt[i - 1] = 0;
      int c = 0;
      for (int i = 0; i < n; i++) c += gt[i] && !gaps[i];
      duty = (double)c / n;
      chunkLen = round(chunkLen / 2);
      gtv->n = normal->n = 0;
      for (int i = 0; i < n; i++) {
        if (gaps[i]) continue;
        if (gt[i]) TRY(iv_push(gtv, i + 1)); else TRY(iv_push(normal, i + 1));
      }
    } else {
      gtv->n = normal->n = 0;
      if (ngt == 0) { for (int i = 0; i < n; i++) if (!gaps[i]) TRY(iv_push(normal, i + 1)); }
      else { for (int i = 0; i < n; i++) if (!gaps[i] && !gt[i]) TRY(iv_push(normal, i + 1)); }
      duty = 0;
    }
  }
  *trend_valid = have_trend;
done:
  free(ts); free(x); free(y); free(steps); free(tsi); free(sub); free(subtr);
  free(gaps); free(gt); free(gt2); free(subg); free(nidx);
  gf_iv_free(&st); gf_iv_free(&en);
  return rc;
}

int gf_identify_astrophysical_events(const double *flux_in, const unsigned char *gaps, int n, const gf_params *p,
                                     double maxDutyCycle, gf_ivec *astro, double *trend, int *trend_valid) {
  int rc = 0, navail = 0;
  double *flux = NULL, *zeros = NULL, *tr2 = NULL;
  gf_ivec gt = {0}, nm = {0}, micro = {0}, nm2 = {0};
  astro->n = 0;
  *trend_valid = 0;
  for (int i = 0; i < n; i++) navail += !gaps[i];
  if (navail == 0) return 0;
  ALLOC(flux, n); ALLOC(zeros, n); ALLOC(tr2, n);
  TRY(gf_identify_giant_transits(flux_in, gaps, n, p, maxDutyCycle, NULL, &gt, &nm, trend, trend_valid));
  if (!*trend_valid) goto done;
  for (int i = 0; i < n; i++) flux[i] = flux_in[i] - trend[i];
  {
    double s = 0.0; int m = 0;
    for (int i = 0; i < n; i++) if (!gaps[i]) { s += flux[i]; m++; }
    double meanFlux = s / m;
    for (int i = 0; i < n; i++) if (!gaps[i]) flux[i] = 2 * meanFlux - flux[i];
  }
  int tv2;
  TRY(gf_identify_giant_transits(flux, gaps, n, p, maxDutyCycle, zeros, &micro, &nm2, tr2, &tv2));
  TRY(iv_set(astro, gt.v, gt.n));
  for (int i = 0; i < micro.n; i++) TRY(iv_push(astro, micro.v[i]));
  iv_sort_unique(astro);
done:
  free(flux); free(zeros); free(tr2);
  gf_iv_free(&gt); gf_iv_free(&nm); gf_iv_free(&micro); gf_iv_free(&nm2);
  return rc;
}

/* ------------------------------------------------------------------ condest / normest1 (Octave 8.4) */

static double sgn(double v) { return (v > 0) - (v < 0); }

/* condest(R) for the upper-triangular R of polyfit (Octave 8.4 condest.m + normest1.m):
 * lu(R) = I * R, Ainv = R \ I, Ainvt = R', Anorm = norm(R, 1),
 * est = Anorm * normest1(@(x) Ainv*x, @(x) Ainvt\x, t = min(n, 5)), random starts from rng.
 * *err = 1 for a failure or for a path where Octave's normest1 itself would raise an error. */
extern void dgemm_(const char *, const char *, const int *, const int *, const int *, const double *,
                   const double *, const int *, const double *, const int *, const double *, double *,
                   const int *, size_t, size_t);

static int all_any_abs_eq(const double *A, int ca, const double *B, int cb, int n) {
  /* all(any(abs(A' * B) == n)) for +-1 / 0 matrices (exact integer products) */
  for (int c = 0; c < cb; c++) {
    int any = 0;
    for (int a = 0; a < ca && !any; a++) {
      double d = 0.0;
      for (int r = 0; r < n; r++) d += A[(size_t)a * n + r] * B[(size_t)c * n + r];
      any = fabs(d) == n;
    }
    if (!any) return 0;
  }
  return 1;
}

static int col_hits(const double *v, const double *B, int cb, int n) {
  /* any(abs(v' * B) == n) */
  for (int c = 0; c < cb; c++) {
    double d = 0.0;
    for (int r = 0; r < n; r++) d += v[r] * B[(size_t)c * n + r];
    if (fabs(d) == n) return 1;
  }
  return 0;
}

double gf_condest_upper(const double *R, int n, gf_rng *rng, int *err) {
  *err = 0;
  if (n == 1) return fabs(R[0]) * fabs(1.0 / R[0]);
  for (int j = 0; j < n; j++) if (R[(size_t)j * n + j] == 0) return INFINITY;
  int t = n < 5 ? n : 5, rc = 0;
  double *Ainv = NULL, *Rt = NULL, *X = NULL, *Y = NULL, *S = NULL, *Sold = NULL, *Z = NULL, *h = NULL, *u = NULL;
  int *idx = NULL, *idx_hist = NULL, *ord = NULL;
  double est = NAN;
  ALLOC(Ainv, (size_t)n * n); ALLOC(Rt, (size_t)n * n); ALLOC(X, (size_t)n * t); ALLOC(Y, (size_t)n * t);
  ALLOC(S, (size_t)n * t); ALLOC(Sold, (size_t)n * t); ALLOC(Z, (size_t)n * t); ALLOC(h, n); ALLOC(u, (size_t)n * t);
  ALLOC(idx, n); ALLOC(idx_hist, n); ALLOC(ord, n);
  for (int j = 0; j < n; j++) Ainv[(size_t)j * n + j] = 1.0;
  TRY(on_mldivide(R, n, Ainv, n, NULL));                 /* Ainv = U \ (L \ P) */
  for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) Rt[(size_t)j * n + i] = R[(size_t)i * n + j];
  double Anorm = 0.0;
  for (int j = 0; j < n; j++) {
    double s = 0.0;
    for (int i = 0; i < n; i++) s += fabs(R[(size_t)j * n + i]);
    if (isnan(s)) { Anorm = NAN; break; }
    if (s > Anorm) Anorm = s;
  }
  /* X = [ones(n,1), sign(2*rand(n,t-1) - 1)] and make its columns non-parallel */
  for (int i = 0; i < n; i++) X[i] = 1.0;
  if (t > 1) {
    TRY(rng->rand(rng, u, n, t - 1));
    for (int k = 0; k < n * (t - 1); k++) X[n + k] = sgn(2 * u[k] - 1);
  }
  {
    int i = 2;
    double imax = fmin((double)t, pow(2.0, n - 1));
    while (i <= imax) {
      if (col_hits(X + (size_t)(i - 1) * n, X, i - 1, n)) {
        TRY(rng->rand(rng, u, n, 1));
        for (int r = 0; r < n; r++) X[(size_t)(i - 1) * n + r] = sgn(2 * u[r] - 1);
      } else i++;
    }
  }
  for (int k = 0; k < n * t; k++) X[k] /= n;
  int xc = t, sc = t, soc = t;                           /* columns of X, S, Sold */
  int it = 0, idx_best = 0, converged = 0, nidx = n;
  double nest = 0, nest_old = 0;
  static const double one = 1.0, zero = 0.0;
  while (!converged && it < 5) {
    it++;
    if (xc == 1) on_mv(Ainv, n, n, X, Y);                /* Y = Ainv * X */
    else dgemm_("N", "N", &n, &xc, &n, &one, Ainv, &n, X, &n, &zero, Y, &n, 1, 1);
    int j = 0;
    nest = NAN;
    for (int c = 0; c < xc; c++) {                       /* [nest, j] = max(sum(abs(Y), 1)) */
      double s = 0.0;
      for (int r = 0; r < n; r++) s += fabs(Y[(size_t)c * n + r]);
      if (!isnan(s) && (isnan(nest) || s > nest)) { nest = s; j = c; }
    }
    if (isnan(nest)) j = 0;
    if ((nest > nest_old) || it == 2) { if (j >= nidx) { rc = -1; goto done; } idx_best = idx[j]; }
    if (nest <= nest_old && it >= 2) { nest = nest_old; break; }
    nest_old = nest;
    memcpy(Sold, S, (size_t)n * sc * sizeof(double));
    soc = sc;
    for (int k = 0; k < n * xc; k++) { double v = sgn(Y[k]); S[k] = v == 0 ? 1 : v; }
    sc = xc;
    int possible_break = 0;
    if (all_any_abs_eq(Sold, soc, S, sc, n)) { possible_break = 1; converged = 1; }
    else if (t > 1) {
      int i = 1;
      double imax = fmin((double)t, pow(2.0, n - 1) - n);
      while (i <= imax) {
        if (i > sc) { rc = -2; goto done; }              /* Octave would index S out of bounds */
        const double *v = S + (size_t)(i - 1) * n;
        if (col_hits(v, S, i - 1, n) || col_hits(v, Sold, soc, n)) {
          TRY(rng->rand(rng, u, n, 1));
          for (int r = 0; r < n; r++) S[(size_t)(i - 1) * n + r] = sgn(2 * u[r] - 1);
        } else i++;
      }
    }
    if (!possible_break) {
      memcpy(Z, S, (size_t)n * sc * sizeof(double));
      TRY(on_mldivide(Rt, n, Z, sc, NULL));              /* Z = Ainvt \ S */
      for (int r = 0; r < n; r++) {                       /* h = max(abs(Z), [], 2) */
        double m = NAN;
        for (int c = 0; c < sc; c++) { double v = fabs(Z[(size_t)c * n + r]); if (!isnan(v) && (isnan(m) || v > m)) m = v; }
        h[r] = m;
      }
      if (it >= 2) {
        double hm = NAN;
        for (int r = 0; r < n; r++) if (!isnan(h[r]) && (isnan(hm) || h[r] > hm)) hm = h[r];
        if (idx_best < 1 || idx_best > n) { rc = -1; goto done; }
        if (hm == h[idx_best - 1]) break;
      }
      for (int r = 0; r < n; r++) ord[r] = r;             /* [h, idx] = sort(h, "descend"), stable */
      for (int a = 1; a < n; a++) {
        int v = ord[a], b = a - 1;
        while (b >= 0) {
          double hb = h[ord[b]], hv = h[v];
          int before = isnan(hv) ? !isnan(hb) : (!isnan(hb) && hv > hb);
          if (!before) break;
          ord[b + 1] = ord[b]; b--;
        }
        ord[b + 1] = v;
      }
      int tmax;
      if (t > 1) {
        int allused = 1;
        for (int k = 0; k < t; k++) allused = allused && idx_hist[ord[k]];
        if (allused) break;
        int m = 0;
        for (int k = 0; k < n; k++) if (!idx_hist[ord[k]]) idx[m++] = ord[k] + 1;
        nidx = m;
        tmax = m < t ? m : t;
        nidx = tmax;
      } else {
        for (int k = 0; k < n; k++) idx[k] = ord[k] + 1;
        nidx = n;
        tmax = 1;
      }
      if (tmax < 1) { rc = -1; goto done; }
      memset(X, 0, (size_t)n * t * sizeof(double));
      for (int k = 0; k < tmax; k++) X[(size_t)k * n + (idx[k] - 1)] = 1;
      for (int k = 0; k < tmax; k++) idx_hist[idx[k] - 1] = 1;
      xc = tmax;
    }
  }
  est = Anorm * nest;
done:
  free(Ainv); free(Rt); free(X); free(Y); free(S); free(Sold); free(Z); free(h); free(u);
  free(idx); free(idx_hist); free(ord);
  if (rc) *err = 1;
  return est;
}

/* ------------------------------------------------------------------ fit_trend */

enum { TREND_ORDERS = 64 };

typedef struct {
  double p[TREND_ORDERS], mu[2];
  double *trend, *R, mci;
  int nc, df, stop;
} trend_row;

/* One immutable input window. Only orders [0, nrows) have been visited. */
typedef struct {
  double *x, *y, *steps, *delta, *nearest;
  trend_row *rows;
  int nrows;
  double aic[TREND_ORDERS];
} trend_cache;

static void trend_clear(trend_cache *c) {
  if (!c->rows) return;
  for (int j = 0; j < c->nrows; j++) {
    free(c->rows[j].trend);
    free(c->rows[j].R);
  }
  free(c->rows);
  free(c->x); free(c->y); free(c->steps); free(c->delta); free(c->nearest);
  *c = (trend_cache){0};
}

/* Append just the next order; count even a partial row for error cleanup. */
static int trend_append(trend_cache *c, int navail, int nsteps, int ncom) {
  int rc = 0, order = c->nrows++;
  trend_row *row = &c->rows[order];
  on_polyfit_s S = {0};
  ALLOC(row->trend, nsteps);
  TRY(on_polyfit(c->x, c->y, navail, order, 1, row->p, &S));
  row->nc = S.nc; row->df = S.df;
  memcpy(row->mu, S.mu, sizeof row->mu);
  TRY(on_polyconf(row->p, c->steps, nsteps, &S, row->trend, c->delta));
  if (!S.df) goto done;

  int K = row->nc;
  double n = ncom, mse = pow(S.normr, 2.0) / n;
  if (c->nearest) {
    double s = 0.0;
    for (int k = 0; k < nsteps; k++) { double d = c->nearest[k] - row->trend[k]; s += sq_el(d, nsteps); }
    mse = s / nsteps;
  }
  if (K != ncom - 1) {
    if (mse > 0) {
      if (log(mse) >= 0) c->aic[order] = 2 * K + n * log(mse) + 2 * K * (K + 1) / (n - K - 1);
      else c->aic[order] = log(n * mse) + 2 * K * (K + 1) / (n - K - 1);
    } else {
      c->aic[order] = INFINITY;
      row->stop = 1;  /* break before condest, unlike K == ncom - 1 */
      goto done;
    }
  } else c->aic[order] = INFINITY;
  row->R = S.R;       /* pivoted R from polyfit, not polyconf's R0 */
  S.R = NULL;
done:
  on_polyfit_free(&S);
  return rc;
}

/* All visits before trend_clear must have identical inputs (except rng and outputs). */
static int fit_trend_cached(trend_cache *c, int ncom, const int *steps_i, int nsteps, const int *avail, int navail,
                            const double *ts, double maxOrderIn, gf_rng *rng, double *trend, int *order_out,
                            double *pcoef, double *mu) {
  int rc = 0;
  if (navail < 1 || nsteps < 0) return -1;
  int maxOrder = (int)(maxOrderIn < navail - 1 ? maxOrderIn : navail - 1);
  if (!c->rows) {
    int cap = maxOrder >= TREND_ORDERS ? TREND_ORDERS : (maxOrder > 0 ? maxOrder + 1 : 1);
    ALLOC(c->rows, cap);
    ALLOC(c->x, navail); ALLOC(c->y, navail);
    ALLOC(c->steps, nsteps); ALLOC(c->delta, nsteps);
    for (int k = 0; k < navail; k++) { c->x[k] = avail[k]; c->y[k] = ts[avail[k] - 1]; }
    for (int k = 0; k < nsteps; k++) c->steps[k] = steps_i[k];
    if (navail > 1 && nsteps > 0 &&
        (avail[navail - 1] < steps_i[nsteps - 1] || avail[0] > steps_i[0])) {
      ALLOC(c->nearest, nsteps);
      on_interp1_nearest_extrap(c->x, c->y, navail, c->steps, nsteps, c->nearest);
    }
  }

  int order = 0;
  double prevCI = 1e9;
  for (;;) {
    if (order >= TREND_ORDERS) return -1;  /* old fit_poly limit, only if reached */
    int fresh = order == c->nrows;
    if (fresh) TRY(trend_append(c, navail, nsteps, ncom));
    trend_row *row = &c->rows[order];
    if (row->df == 0) {
      if (order > 0) order--;
      break;
    }
    if (row->stop) break;
    /* Replay condest even on hits. A different result can expose new orders. */
    int cerr = 0;
    double ce = gf_condest_upper(row->R, row->nc, rng, &cerr);
    if (cerr) { rc = -1; goto done; }
    if (fresh) row->mci = on_mean(c->delta, nsteps);
    if (ce > 1e6) {
      if (--order < 0) return -4;
      break;
    }
    if (order >= maxOrder || row->mci > prevCI) break;
    prevCI = row->mci;
    order++;
  }
  int fitted = order > 0 ? argmin_first(c->aic, order + 1) : 0;
  const trend_row *selected = &c->rows[fitted];
  for (int k = 0; k < nsteps; k++) {
    if (isnan(selected->trend[k])) { fitted = 0; selected = &c->rows[0]; break; }
  }
  if (nsteps) memcpy(trend, selected->trend, (size_t)nsteps * sizeof(double));
  *order_out = fitted;
  if (pcoef) memcpy(pcoef, selected->p, (size_t)selected->nc * sizeof(double));
  if (mu) memcpy(mu, selected->mu, sizeof selected->mu);
done:
  return rc;
}

int gf_fit_trend(const int *steps_i, int nsteps, const int *avail, int navail, const double *ts, double maxOrderIn,
                 gf_rng *rng, double *trend, int *order_out, double *pcoef, double *mu) {
  trend_cache c = {0};
  int ncom = 0;
  for (int a = 0, b = 0; a < nsteps && b < navail;) {
    if (steps_i[a] == avail[b]) { ncom++; a++; b++; } else if (steps_i[a] < avail[b]) a++; else b++;
  }
  int rc = fit_trend_cached(&c, ncom, steps_i, nsteps, avail, navail, ts, maxOrderIn, rng,
                            trend, order_out, pcoef, mu);
  trend_clear(&c);
  return rc;
}

/* ------------------------------------------------------------------ fill_short_gaps */

static int acw_size(const double *tsac, int n, double thr, const unsigned char *zero_mask, int *out) {
  double *x = malloc((size_t)n * sizeof(double)), *r = malloc((size_t)n * sizeof(double));
  if (!x || !r) { free(x); free(r); return -1; }
  for (int i = 0; i < n; i++) x[i] = zero_mask[i] ? 0 : tsac[i];
  if (on_xcorr_biased_pos(x, n, r)) { free(x); free(r); return -1; }
  double mx = NAN;
  for (int i = 0; i < n; i++) { r[i] = fabs(r[i]); if (!isnan(r[i]) && (isnan(mx) || r[i] > mx)) mx = r[i]; }
  int last = 0;
  for (int i = 0; i < n; i++) if (r[i] / mx >= thr) last = i + 1;
  *out = last ? last + 1 : 0;
  free(x); free(r);
  return 0;
}

/* run (maximal block of set mask bits) containing x (1-based); returns length, sets [a, b] */
static int run_at(const unsigned char *m, int n, int x, int *a, int *b) {
  if (x < 1 || x > n || !m[x - 1]) return 0;
  int lo = x, hi = x;
  while (lo > 1 && m[lo - 2]) lo--;
  while (hi < n && m[hi]) hi++;
  *a = lo; *b = hi;
  return hi - lo + 1;
}

/* assess_giant_transit_association */
static void assess(const unsigned char *avail, int anyavail, const unsigned char *astro, int n_astro_set, int n,
                   int i, const double *ts, double *work, int *isMiddle, int *isPart) {
  *isMiddle = 0; *isPart = 0;
  if (!anyavail || !n_astro_set) return;
  int left = i - 1, right = -1;
  for (int k = i + 1; k <= n; k++) if (avail[k - 1]) { right = k; break; }
  int inL = left >= 1 && left <= n && astro[left - 1];
  int inR = right >= 1 && right <= n && astro[right - 1];
  if (!inL && !inR) return;
  if (inL && inR) { *isMiddle = 1; *isPart = 1; return; }
  int a, b, x = inR ? right : left;
  int len = run_at(astro, n, x, &a, &b);
  for (int k = 0; k < len; k++) work[k] = ts[a - 1 + k];
  on_sort_descend(work, len);
  double ref = ts[x - 1];
  int pos = 0;
  for (int k = 0; k < len; k++) if (work[k] <= ref) { pos = k + 1; break; }
  if (inR) {
    if (pos == 0) *isPart = 0;
    else *isPart = !((right - i) >= pos);
  } else {
    if (pos == 0) *isPart = 0;
    else *isPart = (pos - 1) > 2;
  }
}

int gf_fill_short_gaps(const double *ts_in, const unsigned char *gaps, int n, const int *astro_in, int n_astro,
                       int astro_compute, const double *unc_in, const double *trend_in, int nargout,
                       const gf_params *p, gf_rng *rng, double *ts, gf_ivec *astro_out, unsigned char *long_gaps,
                       double *unc, double *trend, int *trend_valid) {
  int rc = 0;
  const int MAX_ADAPT_X = 25;
  double maxCWLimit = p->maxCorrelationWindowXFactor * p->maxArOrderLimit;
  double polyChunk = trunc(p->giantTransitPolyFitChunkLengthInHours * 60 / p->cadenceDurationInMinutes);
  double maxAdapt = maxCWLimit * MAX_ADAPT_X;
  unsigned char *avail = NULL, *astro = NULL, *upward = NULL, *isEnd = NULL, *zm = NULL, *cwmask = NULL;
  double *tsac = NULL, *work = NULL, *trcw = NULL, *tscw = NULL, *r = NULL, *fpe = NULL, *Ri = NULL, *ri = NULL;
  double *xa = NULL, *ya = NULL, *stp = NULL, *dd = NULL, *aar = NULL;
  int *gapcad = NULL, *gst = NULL, *gen = NULL, *cw = NULL, *ar = NULL, *lags = NULL, *keep = NULL, *steps = NULL;
  int ncw = 0, nar = 0, lo = 0, hi = 0, len = 0, nfpe = 0, have_cw = 0;
  gf_ivec av = {0};
  trend_cache tc = {0};
  memcpy(ts, ts_in, (size_t)n * sizeof(double));
  *trend_valid = 0;
  if (unc_in) memcpy(unc, unc_in, (size_t)n * sizeof(double));
  ALLOC(avail, n); ALLOC(astro, n); ALLOC(upward, n); ALLOC(isEnd, n); ALLOC(zm, n); ALLOC(cwmask, n);
  for (int i = 0; i < n; i++) avail[i] = !gaps[i];
  if (trend_in) { memcpy(trend, trend_in, (size_t)n * sizeof(double)); *trend_valid = 1; }
  if (astro_compute) {
    gf_ivec ae = {0};
    int tv = 0;
    TRY(gf_identify_astrophysical_events(ts_in, gaps, n, p, 0.2, &ae, trend, &tv));
    *trend_valid = tv;
    iv_to_mask(ae.v, ae.n, astro, n, 1);
    gf_iv_free(&ae);
  } else iv_to_mask(astro_in, n_astro, astro, n, 1);
  int nun = 0;
  for (int i = 0; i < n; i++) nun += gaps[i] != 0;
  if (nun == 0) {
    memcpy(long_gaps, gaps, (size_t)n);
    if (nargout == 5 && !*trend_valid) {
      TRY(gf_piecewise_robustfit(ts_in, n, polyChunk, p->madXFactor, p->maxDetrendPolyOrder, gaps, trend));
      *trend_valid = 1;
    }
    TRY(mask_to_iv(astro, n, astro_out));
    goto done;
  }
  for (int i = 0; i < n; i++) if (gaps[i]) astro[i] = 0;    /* setdiff(astro, find(gaps)) */
  if (!*trend_valid) {
    TRY(gf_piecewise_robustfit(ts_in, n, polyChunk, p->madXFactor, p->maxDetrendPolyOrder, gaps, trend));
    *trend_valid = 1;
  }
  ALLOC(tsac, n);
  for (int i = 0; i < n; i++) tsac[i] = ts_in[i] - trend[i];
  int wWith, wNo;
  for (int i = 0; i < n; i++) zm[i] = gaps[i] != 0;
  TRY(acw_size(tsac, n, p->arAutoCorrelationThreshold, zm, &wWith));
  for (int i = 0; i < n; i++) zm[i] = gaps[i] || astro[i];
  TRY(acw_size(tsac, n, p->arAutoCorrelationThreshold, zm, &wNo));
  if (wWith > maxAdapt) wWith = (int)maxAdapt;
  if (wNo > maxAdapt) wNo = (int)maxAdapt;
  /* gaps as runs; the first is walked backwards when it starts at cadence 1 */
  ALLOC(gst, n); ALLOC(gen, n); ALLOC(gapcad, n);
  int ng = 0;
  for (int i = 0; i < n;) {
    if (!gaps[i]) { i++; continue; }
    int j = i;
    while (j + 1 < n && gaps[j + 1]) j++;
    gst[ng] = i + 1; gen[ng] = j + 1; ng++;
    i = j + 1;
  }
  int firstFlipped = gst[0] == 1;
  if (firstFlipped) for (int c = gst[0]; c <= gen[0]; c++) isEnd[c - 1] = 1;
  {
    int lastEnd = (ng == 1 && firstFlipped) ? gst[0] : gen[ng - 1];
    if (lastEnd == n) for (int c = gst[ng - 1]; c <= gen[ng - 1]; c++) isEnd[c - 1] = 1;
  }
  ALLOC(work, n); ALLOC(trcw, n); ALLOC(tscw, n); ALLOC(r, n); ALLOC(fpe, n > 64 ? n : 64);   /* fallback path writes nk <= nar <= n values (DeepSeek audit 2026-12-17) */
  ALLOC(cw, n); ALLOC(ar, n);
  ALLOC(lags, n); ALLOC(keep, n); ALLOC(steps, n); ALLOC(xa, n); ALLOC(ya, n); ALLOC(stp, n); ALLOC(dd, n);
  ALLOC(aar, n);
  int n_astro_set = 0, anyavail = 0;
  for (int i = 0; i < n; i++) { n_astro_set += astro[i]; anyavail = anyavail || avail[i]; }
  for (int g = 0; g < ng; g++) {
    int gsize = gen[g] - gst[g] + 1;
    int flip = g == 0 && firstFlipped;
    int gfirst = flip ? gen[g] : gst[g], glast = flip ? gst[g] : gen[g];
    int wasPart = 0, needNew = 0;
    if (gsize > maxCWLimit) continue;
    for (int s = 0; s < gsize; s++) {
      int i = flip ? gen[g] - s : gst[g] + s;
      int isMiddle, isPart;
      assess(avail, anyavail, astro, n_astro_set, n, i, ts, work, &isMiddle, &isPart);
      if (isPart != wasPart) needNew = 1;
      if (i != gfirst) {
        /* iLags = compute_lags(i, indexOfAvailableInARWindow, nTimeSteps) */
        int spanL = i - lo < 0 ? 0 : (i - lo > len ? len : i - lo);
        int spanR = hi - i < 0 ? 0 : (hi - i > len ? len : hi - i);
        int cnt = 0;
        for (int k = 0; k < nar; k++) {
          int lg = ar[k] - i, kp;
          if (spanL == 0) kp = lg < spanR; else if (spanR == 0) kp = lg > -spanL; else kp = lg <= spanR && lg >= -spanL;
          cnt += kp;
        }
        if (cnt == 0) needNew = 1;
      }
      if (i == gfirst || isEnd[i - 1] || needNew) {
        needNew = 0;
        wasPart = isPart;
        double corrLen = fmax(2.0 * gsize, maxCWLimit);
        corrLen = fmax(corrLen, isPart ? wWith : wNo);
        int attempt = 0;
        ncw = 0;
        while (ncw <= 2 && attempt < 5) {
          attempt++;
          long a, b;
          if (i <= glast) { a = (long)(i - attempt * corrLen); b = (long)(glast + attempt * corrLen); }
          else { a = i; b = (long)(i + attempt * corrLen); }
          if (a < 1) a = 1;
          if (b > n) b = n;
          ncw = 0;
          for (long c = a; c <= b; c++)
            if (avail[c - 1] && (isPart || !astro[c - 1])) cw[ncw++] = (int)c;
        }
        if (ncw <= 2) break;
        have_cw = 1;
        lo = cw[0]; hi = cw[ncw - 1]; len = hi - lo + 1;
        for (int k = 0; k < len; k++) steps[k] = lo + k;
        if (isEnd[i - 1]) {
          int ord;
          double pc[64], mu2[2];
          /* cw is sorted and contained in steps = lo:hi, so ncom == ncw. */
          TRY(fit_trend_cached(&tc, ncw, steps, len, cw, ncw, ts, p->maxDetrendPolyOrder,
                               rng, trcw, &ord, pc, mu2));
        } else memcpy(trcw, trend + lo - 1, (size_t)len * sizeof(double));
        memset(cwmask + lo - 1, 0, (size_t)len);
        for (int k = 0; k < ncw; k++) cwmask[cw[k] - 1] = 1;
        for (int k = 0; k < len; k++) tscw[k] = cwmask[lo - 1 + k] ? ts[lo - 1 + k] - trcw[k] : 0;
        if (isMiddle) {
          for (int k = 0; k < ncw; k++) { xa[k] = cw[k]; ya[k] = ts[cw[k] - 1]; }
          for (int k = 0; k < len; k++) stp[k] = steps[k];
          on_interp1_linear(xa, ya, ncw, stp, len, NAN, tscw);
        }
        TRY(on_xcorr_biased_pos(tscw, len, r));
        int maxAR = len / 2 < p->maxArOrderLimit ? len / 2 : (int)p->maxArOrderLimit;
        /* choose_fpe_model_order */
        {
          double m = on_mean(tscw, len);
          for (int k = 0; k < len; k++) dd[k] = tscw[k] - m;
          double E[64];
          if (maxAR < 1 || maxAR > 60) { rc = -5; goto done; }
          TRY(on_burg_energy(dd, len, maxAR, E));   /* only E is used */
          for (int k = 1; k <= maxAR; k++) fpe[k - 1] = E[k] * (len + k) / (len - k);
          nfpe = maxAR;
        }
        int mo = argmin_first(fpe, nfpe) + 1;
        int rightStart = -1, leftStart = -1;
        for (int k = 0; k < ncw; k++) if (cw[k] > i) { rightStart = cw[k]; break; }
        for (int k = ncw - 1; k >= 0; k--) if (cw[k] < i) { leftStart = cw[k]; break; }
        int jatt = 1;
        for (;;) {
          nar = 0;
          int w = mo * jatt;
          for (int k = 0; k < ncw; k++) {
            int c = cw[k];
            int inl = leftStart > 0 && c >= leftStart - w + 1 && c <= leftStart;
            int inr = rightStart > 0 && c >= rightStart && c <= rightStart + w - 1;
            if (inl || inr) ar[nar++] = c;
          }
          if (nar > 0) break;
          jatt++;
          if (jatt > n) { rc = -6; goto done; }
        }
      }
      /* lags */
      int spanL = i - lo < 0 ? 0 : (i - lo > len ? len : i - lo);
      int spanR = hi - i < 0 ? 0 : (hi - i > len ? len : hi - i);
      int nk = 0;
      for (int k = 0; k < nar; k++) {
        int lg = ar[k] - i, kp;
        if (spanL == 0) kp = lg < spanR; else if (spanR == 0) kp = lg > -spanL; else kp = lg <= spanR && lg >= -spanL;
        if (kp) { lags[nk] = lg; keep[nk] = k; nk++; }
      }
      double fitValue, trendValue;
      int useFallback = nk == 0;
      double *avec = NULL;
      if (!useFallback) {
        free(Ri); free(ri);
        Ri = malloc((size_t)nk * nk * sizeof(double)); ri = malloc((size_t)nk * sizeof(double));
        if (!Ri || !ri) { rc = -1; goto done; }
        for (int a = 0; a < nk; a++) {
          ri[a] = r[abs(lags[a])];
          for (int b = 0; b < nk; b++) Ri[(size_t)b * nk + a] = r[abs(lags[a] - lags[b])];
        }
        TRY(on_mldivide(Ri, nk, ri, 1, NULL));
        avec = ri;
        for (int a = 0; a < nk && !useFallback; a++) useFallback = isnan(avec[a]);
      }
      if (useFallback) {
        int ord;
        double pc[64], mu2[2];
        TRY(fit_trend_cached(&tc, ncw, steps, len, cw, ncw, ts, p->maxDetrendPolyOrder,
                             rng, trcw, &ord, pc, mu2));
        if (unc) { for (int k = 0; k < nk; k++) fpe[k] = sq_el(unc[ar[keep[k]] - 1], nk); nfpe = nk; }
        else { for (int k = 0; k < nk; k++) fpe[k] = 0; nfpe = nk; }
        on_polyval(pc, ord + 1, &(double){(double)i}, 1, mu2, &trendValue);
        fitValue = tsac[i - 1];
        needNew = 1;
        if (nfpe == 0) { fpe[0] = 1; nfpe = 1; }
      } else {
        if (i >= lo && i <= hi) trendValue = trcw[i - lo];
        else {
          int ord;
          double pc[64], mu2[2];
          TRY(fit_trend_cached(&tc, ncw, steps, len, cw, ncw, ts, p->maxDetrendPolyOrder,
                               rng, trcw, &ord, pc, mu2));
          on_polyval(pc, ord + 1, &(double){(double)i}, 1, mu2, &trendValue);
        }
        for (int k = 0; k < nk; k++) aar[k] = ts[ar[keep[k]] - 1] - trcw[ar[keep[k]] - lo];
        on_mtv(avec, nk, 1, aar, &fitValue);            /* a' * (...) */
      }
      trend_clear(&tc);  /* never reuse across a cadence write or window change */
      if (unc) {
        double s2 = 0.0;
        for (int k = 0; k < nk; k++) s2 += sq_el(unc[ar[keep[k]] - 1], nk);
        unc[i - 1] = sqrt(nk ? s2 / nk : NAN);
      }
      if (p->gapFillModeIsAddBackPredictionError) {
        double wv;
        TRY(rng->randn1(rng, &wv));
        wv = fmax(fmin(wv, 3), -3);
        ts[i - 1] = fitValue + trendValue + sqrt(vmin_nan(fpe, nfpe)) * wv;
      } else ts[i - 1] = fitValue + trendValue;
      if (isPart) {
        int m = 0;
        for (int k = 0; k < len; k++) if (!astro[lo - 1 + k] && tscw[k] != 0) work[m++] = tscw[k];
        double cmad = on_mad1(work, m);
        if (ts[i - 1] < (trendValue - p->madXFactor * cmad)) {
          if (!astro[i - 1]) { astro[i - 1] = 1; n_astro_set++; }
        } else {
          int first = -1;
          for (int k = glast + 1; k <= n; k++) if (astro[k - 1]) { first = k; break; }
          if (first > 0 && first - 1 == glast && !isEnd[i - 1]) {
            /* first chunk of astroEventsRight = astro(astro > glast): the run starting at first */
            int b = first;
            while (b < n && astro[b]) b++;
            for (int k = first; k <= b; k++) { upward[k - 1] = 1; if (astro[k - 1]) { astro[k - 1] = 0; n_astro_set--; } }
          }
        }
      }
      avail[i - 1] = 1;
    }
  }
  (void)have_cw;
  for (int i = 0; i < n; i++) long_gaps[i] = !avail[i];
  for (int i = 0; i < n; i++) if (upward[i]) astro[i] = 1;
  TRY(mask_to_iv(astro, n, astro_out));
done:
  trend_clear(&tc);
  free(avail); free(astro); free(upward); free(isEnd); free(zm); free(cwmask);
  free(tsac); free(work); free(trcw); free(tscw); free(r); free(fpe); free(Ri); free(ri);
  free(xa); free(ya); free(stp); free(dd); free(aar);
  free(gapcad); free(gst); free(gen); free(cw); free(ar); free(lags); free(keep); free(steps);
  gf_iv_free(&av);
  return rc;
}
