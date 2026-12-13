/* gapfill_unit.mex - test entry points of src/gapfill.c and src/octnum.c, compared against the
 * m-files by tests/octave/gapfill/test_gapfill_units.m.  Usage: out = gapfill_unit(name, args...) */
#include <math.h>
#include <stdlib.h>
#include "gf_common.h"
#include "../octnum.h"

static double *dv(const mxArray *a) { return mxGetPr(a); }
static int nel(const mxArray *a) { return (int)mxGetNumberOfElements(a); }
static mxArray *col(const double *x, int n) {
  mxArray *a = mxCreateDoubleMatrix(n, 1, mxREAL);
  if (n) memcpy(mxGetPr(a), x, (size_t)n * sizeof(double));
  return a;
}
static unsigned char *mask(const mxArray *a) {
  int n = nel(a);
  unsigned char *m = malloc((size_t)(n ? n : 1));
  for (int i = 0; i < n; i++) m[i] = mxIsLogical(a) ? mxGetLogicals(a)[i] != 0 : mxGetPr(a)[i] != 0;
  return m;
}
static int *ints(const mxArray *a) {
  int n = nel(a);
  int *v = malloc((size_t)(n ? n : 1) * sizeof(int));
  for (int i = 0; i < n; i++) v[i] = (int)mxGetPr(a)[i];
  return v;
}

static void unit_impl(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
  char name[64];
  if (nrhs < 1 || mxGetString(prhs[0], name, sizeof name)) mexErrMsgTxt("gapfill_unit(name, ...)");
  gf_rng rng = gfm_rng();
  (void)nlhs;
  if (!strcmp(name, "median")) { plhs[0] = mxCreateDoubleScalar(on_median(dv(prhs[1]), nel(prhs[1]))); return; }
  if (!strcmp(name, "mad1")) { plhs[0] = mxCreateDoubleScalar(on_mad1(dv(prhs[1]), nel(prhs[1]))); return; }
  if (!strcmp(name, "var")) { plhs[0] = mxCreateDoubleScalar(on_var(dv(prhs[1]), nel(prhs[1]))); return; }
  if (!strcmp(name, "std")) { plhs[0] = mxCreateDoubleScalar(on_std(dv(prhs[1]), nel(prhs[1]))); return; }
  if (!strcmp(name, "mean")) { plhs[0] = mxCreateDoubleScalar(on_mean(dv(prhs[1]), nel(prhs[1]))); return; }
  if (!strcmp(name, "norm")) { plhs[0] = mxCreateDoubleScalar(on_norm2(dv(prhs[1]), nel(prhs[1]))); return; }
  if (!strcmp(name, "mldivide")) {                       /* A \ B */
    int n = (int)mxGetM(prhs[1]), m = (int)mxGetN(prhs[2]);
    plhs[0] = mxDuplicateArray(prhs[2]);
    if (on_mldivide(dv(prhs[1]), n, mxGetPr(plhs[0]), m, NULL)) mexErrMsgTxt("mldivide failed");
    return;
  }
  if (!strcmp(name, "mrdivide")) {                       /* A / R */
    int m = (int)mxGetM(prhs[1]), n = (int)mxGetN(prhs[1]);
    plhs[0] = mxCreateDoubleMatrix(m, n, mxREAL);
    if (on_mrdivide(dv(prhs[1]), m, n, dv(prhs[2]), mxGetPr(plhs[0]))) mexErrMsgTxt("mrdivide failed");
    return;
  }
  if (!strcmp(name, "polyfit")) {                        /* x, y, order, use_mu -> p, df, normr, mu, R */
    int nx = nel(prhs[1]), ord = (int)mxGetScalar(prhs[3]), mu = (int)mxGetScalar(prhs[4]);
    double p[64];
    on_polyfit_s S;
    if (on_polyfit(dv(prhs[1]), dv(prhs[2]), nx, ord, mu, p, &S)) mexErrMsgTxt("polyfit failed");
    plhs[0] = col(p, ord + 1);
    plhs[1] = mxCreateDoubleScalar(S.df);
    plhs[2] = mxCreateDoubleScalar(S.normr);
    plhs[3] = col(S.mu, 2);
    plhs[4] = col(S.R, (ord + 1) * (ord + 1));
    on_polyfit_free(&S);
    return;
  }
  if (!strcmp(name, "polyconf")) {                       /* x, y, order, xi -> yi, delta (fit with mu) */
    int nx = nel(prhs[1]), ord = (int)mxGetScalar(prhs[3]), ni = nel(prhs[4]);
    double p[64];
    on_polyfit_s S;
    if (on_polyfit(dv(prhs[1]), dv(prhs[2]), nx, ord, 1, p, &S)) mexErrMsgTxt("polyfit failed");
    plhs[0] = mxCreateDoubleMatrix(ni, 1, mxREAL); plhs[1] = mxCreateDoubleMatrix(ni, 1, mxREAL);
    if (on_polyconf(p, dv(prhs[4]), ni, &S, mxGetPr(plhs[0]), mxGetPr(plhs[1]))) mexErrMsgTxt("polyconf failed");
    on_polyfit_free(&S);
    return;
  }
  if (!strcmp(name, "spline")) {
    int n = nel(prhs[1]), ni = nel(prhs[3]);
    plhs[0] = mxCreateDoubleMatrix(ni, 1, mxREAL);
    if (on_interp1_spline_extrap(dv(prhs[1]), dv(prhs[2]), n, dv(prhs[3]), ni, mxGetPr(plhs[0]))) mexErrMsgTxt("spline failed");
    return;
  }
  if (!strcmp(name, "linear")) {
    int n = nel(prhs[1]), ni = nel(prhs[3]);
    plhs[0] = mxCreateDoubleMatrix(ni, 1, mxREAL);
    on_interp1_linear(dv(prhs[1]), dv(prhs[2]), n, dv(prhs[3]), ni, nrhs > 4 ? mxGetScalar(prhs[4]) : NAN, mxGetPr(plhs[0]));
    return;
  }
  if (!strcmp(name, "nearest")) {
    int n = nel(prhs[1]), ni = nel(prhs[3]);
    plhs[0] = mxCreateDoubleMatrix(ni, 1, mxREAL);
    on_interp1_nearest_extrap(dv(prhs[1]), dv(prhs[2]), n, dv(prhs[3]), ni, mxGetPr(plhs[0]));
    return;
  }
  if (!strcmp(name, "sgolayfilt")) {
    int n = nel(prhs[1]);
    plhs[0] = mxCreateDoubleMatrix(n, 1, mxREAL);
    if (on_sgolayfilt(dv(prhs[1]), n, (int)mxGetScalar(prhs[2]), (int)mxGetScalar(prhs[3]), mxGetPr(plhs[0]))) mexErrMsgTxt("sgolayfilt failed");
    return;
  }
  if (!strcmp(name, "xcorr")) {
    int n = nel(prhs[1]);
    plhs[0] = mxCreateDoubleMatrix(n, 1, mxREAL);
    if (on_xcorr_biased_pos(dv(prhs[1]), n, mxGetPr(plhs[0]))) mexErrMsgTxt("xcorr failed");
    return;
  }
  if (!strcmp(name, "burg")) {
    int n = nel(prhs[1]), p = (int)mxGetScalar(prhs[2]);
    plhs[0] = mxCreateDoubleMatrix(p + 1, 1, mxREAL); plhs[1] = mxCreateDoubleMatrix(p + 1, 1, mxREAL);
    plhs[2] = mxCreateDoubleMatrix(p > 0 ? p : 1, 1, mxREAL);
    if (on_burg(dv(prhs[1]), n, p, mxGetPr(plhs[0]), mxGetPr(plhs[1]), mxGetPr(plhs[2]))) mexErrMsgTxt("burg failed");
    return;
  }
  if (!strcmp(name, "robustfit")) {                      /* X (n x k), y -> b, s */
    int n = (int)mxGetM(prhs[2]), k = (int)mxGetN(prhs[1]);
    if (mxIsEmpty(prhs[1])) k = 0;
    double s;
    plhs[0] = mxCreateDoubleMatrix(k + 1, 1, mxREAL);
    if (gf_robustfit(dv(prhs[1]), n, k, dv(prhs[2]), mxGetPr(plhs[0]), &s)) mexErrMsgTxt("robustfit failed");
    plhs[1] = mxCreateDoubleScalar(s);
    return;
  }
  if (!strcmp(name, "piecewise")) {                      /* ts, chunk, madX, maxOrder, gaps */
    int n = nel(prhs[1]);
    unsigned char *g = mask(prhs[5]);
    plhs[0] = mxCreateDoubleMatrix(n, 1, mxREAL);
    int e = gf_piecewise_robustfit(dv(prhs[1]), n, mxGetScalar(prhs[2]), mxGetScalar(prhs[3]), mxGetScalar(prhs[4]), g, mxGetPr(plhs[0]));
    free(g);
    if (e) mexErrMsgTxt("piecewise failed");
    return;
  }
  if (!strcmp(name, "condest")) {
    int n = (int)mxGetM(prhs[1]), err;
    plhs[0] = mxCreateDoubleScalar(gf_condest_upper(dv(prhs[1]), n, &rng, &err));
    if (err) mexErrMsgTxt("condest failed");
    return;
  }
  if (!strcmp(name, "fit_trend")) {                      /* steps, avail, ts, maxOrder -> trend, order, p, mu */
    int ns = nel(prhs[1]), na = nel(prhs[2]), ord;
    int *st = ints(prhs[1]), *av = ints(prhs[2]);
    double pc[64], mu[2];
    plhs[0] = mxCreateDoubleMatrix(ns, 1, mxREAL);
    int e = gf_fit_trend(st, ns, av, na, dv(prhs[3]), mxGetScalar(prhs[4]), &rng, mxGetPr(plhs[0]), &ord, pc, mu);
    free(st); free(av);
    if (e) mexErrMsgTxt("fit_trend failed");
    plhs[1] = mxCreateDoubleScalar(ord);
    plhs[2] = col(pc, ord + 1);
    plhs[3] = col(mu, 2);
    return;
  }
  if (!strcmp(name, "giant") || !strcmp(name, "astro")) { /* ts, gaps, params [, maxDuty, trend] */
    int n = nel(prhs[1]), tv = 0;
    unsigned char *g = mask(prhs[2]);
    gf_params p;
    if (gfm_params(prhs[3], &p)) mexErrMsgTxt("bad params");
    gf_ivec a = {0}, b = {0};
    double *tr = malloc((size_t)n * sizeof(double));
    int e;
    if (!strcmp(name, "giant"))
      e = gf_identify_giant_transits(dv(prhs[1]), g, n, &p, mxGetScalar(prhs[4]), nrhs > 5 && !mxIsEmpty(prhs[5]) ? dv(prhs[5]) : NULL, &a, &b, tr, &tv);
    else e = gf_identify_astrophysical_events(dv(prhs[1]), g, n, &p, nrhs > 4 ? mxGetScalar(prhs[4]) : 0.2, &a, tr, &tv);
    free(g);
    if (e) { free(tr); mexErrMsgTxt("giant/astro failed"); }
    double *t = malloc((size_t)(a.n + b.n + 1) * sizeof(double));
    for (int i = 0; i < a.n; i++) t[i] = a.v[i];
    plhs[0] = col(t, a.n);
    for (int i = 0; i < b.n; i++) t[i] = b.v[i];
    plhs[1] = col(t, b.n);
    plhs[2] = tv ? col(tr, n) : mxCreateDoubleMatrix(0, 0, mxREAL);
    free(t); free(tr); gf_iv_free(&a); gf_iv_free(&b);
    return;
  }
  mexErrMsgTxt("unknown test name");
}

void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
  mxArray *out[8] = {0};
  unit_impl(nlhs, out, nrhs, prhs);
  int want = nlhs < 1 ? 1 : nlhs;
  for (int k = 0; k < 8; k++) {
    if (k < want) plhs[k] = out[k] ? out[k] : mxCreateDoubleMatrix(0, 0, mxREAL);
    else if (out[k]) mxDestroyArray(out[k]);
  }
}
