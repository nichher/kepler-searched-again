/* compute_periods_mex.c: the period-grid loop of NASA's compute_search_periods.m (subfunction
 * compute_periods) in C, same double arithmetic step by step (build with -ffp-contract=off: no FMA).
 *   p = compute_periods_mex(minP, maxP, maxFoldings, maxSep, nCadences)   -> column vector
 * Used by tests/octave/fast_shims/compute_search_periods.m (KR_FAST_TPS=1); Octave runs NASA's
 * scalar while-loop over ~4 million periods twice per duration at ~100 us per step. */
#include "mex.h"
#include <math.h>
#include <stdlib.h>
static size_t run(double minP, double maxP, double maxF, double maxSep, double nCad, double *out) {
  size_t k = 0; double p = minP;
  while (p <= maxP) {
    if (out) out[k] = p;
    double nT = ceil(nCad / p);
    if (maxF != -1) nT = nT < maxF ? nT : maxF;          /* min(ceil(nCadences/period), maxFoldings) */
    double d = maxSep / nT; if (!(d < 1)) d = 1;                     /* min(maxSep/nT, 1) */
    if (d == 1 && p < ceil(p)) p = ceil(p); else p = p + d;
    k++;
  }
  return k;
}
void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
  if (nrhs != 5) mexErrMsgTxt("compute_periods_mex: five inputs required");
  double a[5]; for (int i = 0; i < 5; i++) a[i] = mxGetScalar(prhs[i]);
  size_t n = run(a[0], a[1], a[2], a[3], a[4], NULL);
  plhs[0] = mxCreateDoubleMatrix(n, 1, mxREAL);
  run(a[0], a[1], a[2], a[3], a[4], mxGetPr(plhs[0]));
}
