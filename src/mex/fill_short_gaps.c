/* fill_short_gaps.mex - drop-in for NASA's tps/search/mfiles/fill_short_gaps.m, running the C port
 * (src/gapfill.c). Place its directory ahead of NASA's on the path. A renamed copy of the original
 * m-file, fill_short_gaps_orig.m, must sit next to it: it is used whenever the port does not cover a
 * call (or fails), so results never silently change.
 * KR_GAPFILL_MODE: unset / "c" = C port (m-file fallback); "m" = always the m-file;
 *   "check" = run both from the same random-number state, report every difference on stderr and
 *   return the m-file's outputs (the run stays exactly NASA's). */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "gf_common.h"

static int mode_get(void) {
  const char *m = getenv("KR_GAPFILL_MODE");
  if (!m || !*m || !strcmp(m, "c")) return 0;
  if (!strcmp(m, "m")) return 1;
  if (!strcmp(m, "check")) return 2;
  return 0;
}

static mxArray *col_from(const double *x, int n) {
  mxArray *a = mxCreateDoubleMatrix(n, 1, mxREAL);
  if (n) memcpy(mxGetPr(a), x, (size_t)n * sizeof(double));
  return a;
}

static int get_vec(const mxArray *a, double *out, int n) {           /* double or logical, n values */
  if ((int)mxGetNumberOfElements(a) != n) return -1;
  if (mxIsDouble(a) && !mxIsComplex(a)) { memcpy(out, mxGetPr(a), (size_t)n * sizeof(double)); return 0; }
  if (mxIsLogical(a)) { const mxLogical *l = mxGetLogicals(a); for (int i = 0; i < n; i++) out[i] = l[i]; return 0; }
  return -1;
}

/* returns 0 and fills plhs, or < 0 (caller falls back to the m-file) */
static int run_c(int nlhs, mxArray **plhs, int nrhs, const mxArray **prhs, gf_rng *rng) {
  if (nrhs < 5 || nrhs > 7 || nlhs > 5) return -1;
  const mxArray *ats = prhs[0], *agp = prhs[1], *aas = prhs[2];
  if (!mxIsDouble(ats) || mxIsComplex(ats) || mxGetN(ats) != 1 || mxGetNumberOfDimensions(ats) != 2) return -2;
  int n = (int)mxGetM(ats);
  if (n < 1) return -2;
  if (mxGetScalar(prhs[3]) != 0) return -3;                         /* debug plotting: m-file */
  gf_params p;
  if (gfm_params(prhs[4], &p)) return -4;
  int rc = 0, early = 0, nun = 0, astro_compute = 0, na = 0, trend_valid = 0;
  double *gd = NULL, *unc = NULL, *trend = NULL, *ts_out = NULL, *unc_out = NULL, *trend_out = NULL;
  unsigned char *gaps = NULL, *lg = NULL;
  int *astro = NULL;
  gf_ivec ao = {0};
  gd = malloc((size_t)n * sizeof(double)); gaps = malloc((size_t)n); lg = malloc((size_t)n);
  ts_out = malloc((size_t)n * sizeof(double)); unc_out = malloc((size_t)n * sizeof(double));
  trend_out = malloc((size_t)n * sizeof(double));
  if (!gd || !gaps || !lg || !ts_out || !unc_out || !trend_out) { rc = -5; goto done; }
  if (get_vec(agp, gd, n)) { rc = -6; goto done; }
  for (int i = 0; i < n; i++) { gaps[i] = gd[i] != 0; nun += gaps[i]; }
  early = nun == 0;
  if (!mxIsEmpty(aas)) {
    if (!mxIsDouble(aas) || mxIsComplex(aas)) { rc = -7; goto done; }
    na = (int)mxGetNumberOfElements(aas);
    const double *v = mxGetPr(aas);
    astro_compute = 1;
    for (int i = 0; i < na; i++) astro_compute = astro_compute && v[i] == 0;
    if (!astro_compute) {
      astro = malloc((size_t)na * sizeof(int));
      if (!astro) { rc = -5; goto done; }
      for (int i = 0; i < na; i++) {
        if (!(v[i] >= 1 && v[i] <= n && v[i] == floor(v[i]))) { rc = -8; goto done; }
        astro[i] = (int)v[i];
      }
    }
  }
  if (nrhs >= 6 && !mxIsEmpty(prhs[5])) {
    unc = malloc((size_t)n * sizeof(double));
    if (!unc || !mxIsDouble(prhs[5]) || get_vec(prhs[5], unc, n)) { rc = -9; goto done; }
  }
  if (nrhs >= 7 && !mxIsEmpty(prhs[6])) {
    trend = malloc((size_t)n * sizeof(double));
    if (!trend || !mxIsDouble(prhs[6]) || get_vec(prhs[6], trend, n)) { rc = -10; goto done; }
  }
  rc = gf_fill_short_gaps(mxGetPr(ats), gaps, n, astro, astro_compute ? 0 : na, astro_compute, unc, trend, nlhs, &p,
                          rng, ts_out, &ao, lg, unc ? unc_out : NULL, trend_out, &trend_valid);
  if (rc) { rc = rc * 100; goto done; }
  if (nlhs >= 5 && !trend_valid) { rc = -11; goto done; }
  plhs[0] = col_from(ts_out, n);
  if (nlhs >= 2) {
    if (early && !astro_compute) plhs[1] = mxDuplicateArray(aas);
    else {
      double *t = malloc((size_t)(ao.n > 0 ? ao.n : 1) * sizeof(double));
      for (int i = 0; i < ao.n; i++) t[i] = ao.v[i];
      plhs[1] = col_from(t, ao.n);
      free(t);
    }
  }
  if (nlhs >= 3) {
    if (early) plhs[2] = mxDuplicateArray(agp);
    else {
      plhs[2] = mxCreateLogicalMatrix(mxGetM(agp), mxGetN(agp));
      mxLogical *l = mxGetLogicals(plhs[2]);
      for (int i = 0; i < n; i++) l[i] = lg[i];
    }
  }
  if (nlhs >= 4) {
    if (unc) { plhs[3] = mxDuplicateArray(prhs[5]); memcpy(mxGetPr(plhs[3]), unc_out, (size_t)n * sizeof(double)); }
    else plhs[3] = mxCreateDoubleMatrix(0, 0, mxREAL);
  }
  if (nlhs >= 5) {
    if (trend && !astro_compute) plhs[4] = mxDuplicateArray(prhs[6]);
    else plhs[4] = col_from(trend_out, n);
  }
done:
  free(gd); free(gaps); free(lg); free(ts_out); free(unc_out); free(trend_out); free(unc); free(trend); free(astro);
  gf_iv_free(&ao);
  return rc;
}

static void call_orig(int nlhs, mxArray **plhs, int nrhs, const mxArray **prhs) {
  mexCallMATLAB(nlhs, plhs, nrhs, (mxArray **)prhs, "fill_short_gaps_orig");
}

/* bitwise comparison of two numeric arrays: returns number of differing elements (-1: size differs) */
static long cmp_arrays(const mxArray *a, const mxArray *b, double *maxd) {
  *maxd = 0;
  size_t na = mxGetNumberOfElements(a), nb = mxGetNumberOfElements(b);
  /* the same class, shape and realness first: a row for a column, or double for logical, can change
     what later code does with the value even when the numbers agree */
  if (na != nb || mxGetClassID(a) != mxGetClassID(b) || mxGetNumberOfDimensions(a) != mxGetNumberOfDimensions(b)
      || mxIsComplex(a) || mxIsComplex(b) || mxIsSparse(a) || mxIsSparse(b)) return -1;
  for (mwSize d = 0; d < mxGetNumberOfDimensions(a); d++) if (mxGetDimensions(a)[d] != mxGetDimensions(b)[d]) return -1;
  long nd = 0;
  for (size_t i = 0; i < na; i++) {
    double x = mxIsLogical(a) ? mxGetLogicals(a)[i] : mxGetPr(a)[i];
    double y = mxIsLogical(b) ? mxGetLogicals(b)[i] : mxGetPr(b)[i];
    if (memcmp(&x, &y, sizeof x) != 0 && !(isnan(x) && isnan(y))) {
      nd++;
      double d = fabs(x - y);
      if (d > *maxd || isnan(d)) *maxd = d;
    }
  }
  return nd;
}

/* raw comparison (RNG states are uint32): 0 if identical, else 1 */
static long cmp_bytes(const mxArray *a, const mxArray *b) {
  size_t na = mxGetNumberOfElements(a) * mxGetElementSize(a), nb = mxGetNumberOfElements(b) * mxGetElementSize(b);
  if (na != nb) return 1;
  return memcmp(mxGetData(a), mxGetData(b), na) != 0;
}

static long ncalls = 0, nfallback = 0, nmismatch = 0;

void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
  int mode = mode_get(), want = nlhs < 1 ? 1 : nlhs;
  ncalls++;
  if (mode == 1) { call_orig(want, plhs, nrhs, prhs); return; }
  gf_rng rng = gfm_rng();
  if (mode == 0) {
    mxArray *sR = gfm_get_state("rand"), *sN = gfm_get_state("randn");
    int rc = run_c(want, plhs, nrhs, prhs, &rng);
    if (rc) {
      nfallback++;
      fprintf(stderr, "fill_short_gaps.mex: C port declined (code %d), using the m-file\n", rc);
      gfm_set_state("rand", sR); gfm_set_state("randn", sN);
      call_orig(want, plhs, nrhs, prhs);
    }
    mxDestroyArray(sR); mxDestroyArray(sN);
    return;
  }
  /* check mode */
  mxArray *sR = gfm_get_state("rand"), *sN = gfm_get_state("randn");
  mxArray *outc[5] = {0};
  int rc = run_c(want, outc, nrhs, prhs, &rng);
  mxArray *cR = gfm_get_state("rand"), *cN = gfm_get_state("randn");
  gfm_set_state("rand", sR); gfm_set_state("randn", sN);
  call_orig(want, plhs, nrhs, prhs);
  int n = (int)mxGetNumberOfElements(prhs[0]), ng = 0;
  if (nrhs >= 2) { double *g = malloc((size_t)n * sizeof(double)); if (g && !get_vec(prhs[1], g, n)) for (int i = 0; i < n; i++) ng += g[i] != 0; free(g); }
  if (rc) {
    nfallback++;
    fprintf(stderr, "gapfill-check call %ld n %d gaps %d: C declined (code %d)\n", ncalls, n, ng, rc);
  } else {
    double md[5] = {0}, dR, dN;
    long nd[5] = {0};
    int bad = 0;
    for (int k = 0; k < want; k++) { nd[k] = cmp_arrays(outc[k], plhs[k], &md[k]); bad = bad || nd[k] != 0; }
    mxArray *mR = gfm_get_state("rand"), *mN = gfm_get_state("randn");
    long rR = cmp_bytes(cR, mR), rN = cmp_bytes(cN, mN);
    mxDestroyArray(mR); mxDestroyArray(mN);
    (void)dR; (void)dN;
    bad = bad || rR != 0 || rN != 0;
    if (bad) nmismatch++;
    fprintf(stderr, "gapfill-check call %ld n %d gaps %d nout %d: %s", ncalls, n, ng, want, bad ? "MISMATCH" : "identical");
    if (bad) {
      for (int k = 0; k < want; k++) fprintf(stderr, " out%d %ld/%.3g", k + 1, nd[k], md[k]);
      fprintf(stderr, " rand %ld randn %ld", rR, rN);
    }
    fprintf(stderr, "\n");
  }
  for (int k = 0; k < 5; k++) if (outc[k]) mxDestroyArray(outc[k]);
  mxDestroyArray(sR); mxDestroyArray(sN); mxDestroyArray(cR); mxDestroyArray(cN);
}
