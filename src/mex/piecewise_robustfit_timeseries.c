/* piecewise_robustfit_timeseries.mex - drop-in for NASA's common/mfiles/stat_dsp/piecewise_robustfit_timeseries.m,
 * running gf_piecewise_robustfit (src/gapfill.c: the same port fill_short_gaps.mex uses inside, checked bit for
 * bit there). Why: fill_gaps_in_time_series.m calls the m-file once per long gap chunk; for KBonus background
 * sources (whole quarters off the stamp) that was ~5 s of each star's ~23 s stitch (robustfit, wfit, madsigma,
 * tcdf, qr). Deterministic (no random numbers).
 * A renamed copy of the m-file, piecewise_robustfit_timeseries_orig.m, must sit next to it: calls the port does
 * not cover (shapes, classes, nargin, chunk < 1) and failures go there, so results never silently change.
 * KR_GAPFILL_MODE: unset / "c" = C port (m-file fallback); "m" = always the m-file; "check" = run both, report
 * every difference on stderr ("robustfit-check ... identical|MISMATCH") and return the m-file's output. */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "gf_common.h"

static int mode_get(void) {
  const char *m = getenv("KR_GAPFILL_MODE");
  if (!m || !*m || !strcmp(m, "c")) return 0;
  if (!strcmp(m, "m")) return 1;
  if (!strcmp(m, "check")) return 2;
  static int warned = 0;   /* MAI-2: an unknown value (typo) must not silently select the C port */
  if (!warned) { fprintf(stderr, "piecewise_robustfit_timeseries.mex: unknown KR_GAPFILL_MODE '%s', using the m-file\n", m); warned = 1; }
  return 1;
}

static int scalar_ok(const mxArray *a) {
  return mxIsDouble(a) && !mxIsComplex(a) && !mxIsSparse(a) && mxGetNumberOfElements(a) == 1;
}

static int run_c(int nlhs, mxArray **plhs, int nrhs, const mxArray **prhs) {
  if (nrhs != 5 || nlhs > 1) return -1;
  const mxArray *ats = prhs[0], *agp = prhs[4];
  if (!mxIsDouble(ats) || mxIsComplex(ats) || mxIsSparse(ats) || mxGetNumberOfDimensions(ats) != 2 || mxGetN(ats) != 1) return -2;
  int n = (int)mxGetM(ats);
  if (n < 1) return -2;
  for (int k = 1; k <= 3; k++)
    if (!scalar_ok(prhs[k])) return -3;
  double chunk = mxGetScalar(prhs[1]), madX = mxGetScalar(prhs[2]), maxOrder = mxGetScalar(prhs[3]);
  /* MAI-2 (high): a negative maxOrder reached robust_poly_fit_chunk as P = -1 and read coef[0]. Only the values
     NASA's callers pass take the C port: chunk >= 1 (after rounding), finite madX >= 0, integral maxOrder >= 0. */
  if (!(isfinite(chunk) && round(chunk) >= 1 && round(chunk) < 1e9)) return -4;
  if (!(isfinite(madX) && madX >= 0)) return -4;
  if (!(isfinite(maxOrder) && maxOrder >= 0 && maxOrder == floor(maxOrder) && maxOrder < 64)) return -4;
  /* gap mask: same shape as the time series (n x 1), logical, or real double without NaN */
  if (mxGetNumberOfDimensions(agp) != 2 || (int)mxGetM(agp) != n || mxGetN(agp) != 1 || mxIsSparse(agp)
      || !(mxIsLogical(agp) || (mxIsDouble(agp) && !mxIsComplex(agp)))) return -5;
  if (mxIsDouble(agp)) { const double *d = mxGetPr(agp); for (int i = 0; i < n; i++) if (isnan(d[i])) return -5; }
  unsigned char *gaps = malloc((size_t)n);
  double *out = malloc((size_t)n * sizeof(double));
  if (!gaps || !out) { free(gaps); free(out); return -6; }
  if (mxIsLogical(agp)) { const mxLogical *l = mxGetLogicals(agp); for (int i = 0; i < n; i++) gaps[i] = l[i] != 0; }
  else { const double *d = mxGetPr(agp); for (int i = 0; i < n; i++) gaps[i] = d[i] != 0; }
  int rc = gf_piecewise_robustfit(mxGetPr(ats), n, chunk, madX, maxOrder, gaps, out);
  if (rc == 0) { plhs[0] = mxCreateDoubleMatrix(n, 1, mxREAL); memcpy(mxGetPr(plhs[0]), out, (size_t)n * sizeof(double)); }
  free(gaps); free(out);
  return rc ? rc * 100 : 0;
}

static void call_orig(int nlhs, mxArray **plhs, int nrhs, const mxArray **prhs) {
  mexCallMATLAB(nlhs, plhs, nrhs, (mxArray **)prhs, "piecewise_robustfit_timeseries_orig");
}

static long ncalls = 0;

void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
  int mode = mode_get(), want = nlhs < 1 ? 1 : nlhs;
  ncalls++;
  if (mode == 1) { call_orig(want, plhs, nrhs, prhs); return; }
  if (mode == 0) {
    int rc = run_c(want, plhs, nrhs, prhs);
    if (rc) {
      fprintf(stderr, "piecewise_robustfit_timeseries.mex: C port declined (code %d), using the m-file\n", rc);
      call_orig(want, plhs, nrhs, prhs);
    }
    return;
  }
  mxArray *outc[1] = {0};
  int rc = run_c(want, outc, nrhs, prhs);
  call_orig(want, plhs, nrhs, prhs);
  int n = nrhs > 0 ? (int)mxGetNumberOfElements(prhs[0]) : 0;
  if (rc) { fprintf(stderr, "robustfit-check call %ld n %d: C declined (code %d)\n", ncalls, n, rc); return; }
  const mxArray *a = outc[0], *b = plhs[0];
  long nd = 0, nnan = 0, nzero = 0; double md = 0;
  int shape = mxGetClassID(a) != mxGetClassID(b) || mxGetM(a) != mxGetM(b) || mxGetN(a) != mxGetN(b) || mxIsComplex(b);
  if (!shape)
    for (size_t i = 0; i < mxGetNumberOfElements(a); i++) {
      double x = mxGetPr(a)[i], y = mxGetPr(b)[i];
      if (memcmp(&x, &y, sizeof x)) {   /* bitwise, NaN payload and sign of zero included (MAI-2) */
        if (isnan(x) && isnan(y)) nnan++; else if (x == y) nzero++; else { nd++; if (fabs(x - y) > md) md = fabs(x - y); }
      }
    }
  fprintf(stderr, "robustfit-check call %ld n %d: %s", ncalls, n, (shape || nd || nnan || nzero) ? "MISMATCH" : "identical");
  if (nnan) fprintf(stderr, " %ld NaN-payload", nnan);
  if (nzero) fprintf(stderr, " %ld signed-zero", nzero);
  if (shape) fprintf(stderr, " shape %dx%d vs %dx%d", (int)mxGetM(a), (int)mxGetN(a), (int)mxGetM(b), (int)mxGetN(b));
  if (nd) fprintf(stderr, " %ld values, max |diff| %.3g", nd, md);
  fprintf(stderr, "\n");
  mxDestroyArray(outc[0]);
}
