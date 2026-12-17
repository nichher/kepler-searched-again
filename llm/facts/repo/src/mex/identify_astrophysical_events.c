/* identify_astrophysical_events.mex - drop-in for NASA's dv/validate/mfiles/cotrending/
 * identify_astrophysical_events.m (used by TPS's identify_outliers_by_quarter and fill_short_gaps),
 * running the C port in src/gapfill.c. No random numbers are involved. A renamed copy of the
 * original, identify_astrophysical_events_orig.m, must sit next to it: it handles what the port does
 * not cover (singleton removal) and is the reference of KR_GAPFILL_MODE=check (see fill_short_gaps.c). */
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

static int run_c(int nlhs, mxArray **plhs, int nrhs, const mxArray **prhs) {
  if (nrhs < 3 || nrhs > 5 || nlhs > 2) return -1;
  const mxArray *af = prhs[0], *ag = prhs[1];
  if (!mxIsDouble(af) || mxIsComplex(af)) return -2;
  int n = (int)mxGetNumberOfElements(af);
  if (n < 1 || mxGetNumberOfDimensions(af) != 2 || (mxGetM(af) != 1 && mxGetN(af) != 1)) return -2;
  if (nrhs >= 4 && !mxIsEmpty(prhs[3]) && mxGetScalar(prhs[3]) != 0) return -3;   /* singleton removal */
  double maxDuty = 0.2;
  if (nrhs >= 5) maxDuty = mxGetScalar(prhs[4]);
  gf_params p;
  if (gfm_params(prhs[2], &p)) return -4;
  unsigned char *g = calloc((size_t)n, 1);
  double *tr = malloc((size_t)n * sizeof(double));
  if (!g || !tr) { free(g); free(tr); return -5; }
  if (!mxIsEmpty(ag)) {
    if ((int)mxGetNumberOfElements(ag) != n) { free(g); free(tr); return -6; }
    for (int i = 0; i < n; i++) g[i] = mxIsLogical(ag) ? mxGetLogicals(ag)[i] != 0 : mxGetPr(ag)[i] != 0;
  }
  gf_ivec a = {0};
  int tv = 0, rc = gf_identify_astrophysical_events(mxGetPr(af), g, n, &p, maxDuty, &a, tr, &tv);
  if (rc) { free(g); free(tr); gf_iv_free(&a); return rc * 100; }
  plhs[0] = mxCreateDoubleMatrix(a.n, a.n ? 1 : 0, mxREAL);
  for (int i = 0; i < a.n; i++) mxGetPr(plhs[0])[i] = a.v[i];
  if (nlhs >= 2) {
    if (tv) { plhs[1] = mxCreateDoubleMatrix(n, 1, mxREAL); memcpy(mxGetPr(plhs[1]), tr, (size_t)n * sizeof(double)); }
    else plhs[1] = mxCreateDoubleMatrix(0, 0, mxREAL);
  }
  free(g); free(tr); gf_iv_free(&a);
  return 0;
}

static long cmp_arrays(const mxArray *a, const mxArray *b) {
  size_t na = mxGetNumberOfElements(a), nb = mxGetNumberOfElements(b);
  if (na != nb || mxGetClassID(a) != mxGetClassID(b) || mxGetNumberOfDimensions(a) != mxGetNumberOfDimensions(b)
      || mxIsComplex(a) || mxIsComplex(b) || mxIsSparse(a) || mxIsSparse(b)) return -1;
  for (mwSize d = 0; d < mxGetNumberOfDimensions(a); d++) if (mxGetDimensions(a)[d] != mxGetDimensions(b)[d]) return -1;
  if (!mxIsDouble(a)) return memcmp(mxGetData(a), mxGetData(b), na * mxGetElementSize(a)) != 0;
  long nd = 0;
  for (size_t i = 0; i < na; i++) {
    double x = mxGetPr(a)[i], y = mxGetPr(b)[i];
    if (memcmp(&x, &y, sizeof x) != 0 && !(isnan(x) && isnan(y))) nd++;
  }
  return nd;
}

static long ncalls = 0;

void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
  int mode = mode_get(), want = nlhs < 1 ? 1 : nlhs;
  ncalls++;
  if (mode == 1) { mexCallMATLAB(want, plhs, nrhs, (mxArray **)prhs, "identify_astrophysical_events_orig"); return; }
  if (mode == 0) {
    int rc = run_c(want, plhs, nrhs, prhs);
    if (rc) {
      fprintf(stderr, "identify_astrophysical_events.mex: C port declined (code %d), using the m-file\n", rc);
      mexCallMATLAB(want, plhs, nrhs, (mxArray **)prhs, "identify_astrophysical_events_orig");
    }
    return;
  }
  mxArray *outc[2] = {0};
  int rc = run_c(want, outc, nrhs, prhs);
  mexCallMATLAB(want, plhs, nrhs, (mxArray **)prhs, "identify_astrophysical_events_orig");
  int n = (int)mxGetNumberOfElements(prhs[0]);
  if (rc) fprintf(stderr, "astro-check call %ld n %d: C declined (code %d)\n", ncalls, n, rc);
  else {
    long d0 = cmp_arrays(outc[0], plhs[0]), d1 = want > 1 ? cmp_arrays(outc[1], plhs[1]) : 0;
    fprintf(stderr, "astro-check call %ld n %d nout %d: %s", ncalls, n, want, (d0 || d1) ? "MISMATCH" : "identical");
    if (d0 || d1) fprintf(stderr, " out1 %ld out2 %ld", d0, d1);
    fprintf(stderr, "\n");
  }
  for (int k = 0; k < 2; k++) if (outc[k]) mxDestroyArray(outc[k]);
}
