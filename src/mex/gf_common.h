/* gf_common.h - shared helpers for the gap-filling mex files: Octave's global rand / randn streams
 * reached through mexCallMATLAB, so C and m-file code draw identical numbers. */
#ifndef GF_COMMON_H
#define GF_COMMON_H
#include "mex.h"
#include <string.h>
#include "../gapfill.h"

static int gfm_randn1(gf_rng *r, double *out) {
  (void)r;
  mxArray *o = NULL, *in[2];
  in[0] = mxCreateDoubleScalar(1); in[1] = mxCreateDoubleScalar(1);
  int e = mexCallMATLAB(1, &o, 2, in, "randn");
  mxDestroyArray(in[0]); mxDestroyArray(in[1]);
  if (e || !o) return -1;
  *out = mxGetScalar(o);
  mxDestroyArray(o);
  return 0;
}

static int gfm_rand(gf_rng *r, double *out, int nrow, int ncol) {
  (void)r;
  if (nrow * ncol == 0) return 0;
  mxArray *o = NULL, *in[2];
  in[0] = mxCreateDoubleScalar(nrow); in[1] = mxCreateDoubleScalar(ncol);
  int e = mexCallMATLAB(1, &o, 2, in, "rand");
  mxDestroyArray(in[0]); mxDestroyArray(in[1]);
  if (e || !o || mxGetNumberOfElements(o) != (size_t)nrow * ncol) return -1;
  memcpy(out, mxGetPr(o), (size_t)nrow * ncol * sizeof(double));
  mxDestroyArray(o);
  return 0;
}

static gf_rng gfm_rng(void) { gf_rng r; r.randn1 = gfm_randn1; r.rand = gfm_rand; r.ctx = NULL; return r; }

/* state = gen("state") / gen("state", s) */
static mxArray *gfm_get_state(const char *gen) {
  mxArray *o = NULL, *in = mxCreateString("state");
  mexCallMATLAB(1, &o, 1, &in, gen);
  mxDestroyArray(in);
  return o;
}
static void gfm_set_state(const char *gen, const mxArray *s) {
  mxArray *in[2];
  in[0] = mxCreateString("state"); in[1] = mxDuplicateArray(s);
  mexCallMATLAB(0, NULL, 2, in, gen);
  mxDestroyArray(in[0]); mxDestroyArray(in[1]);
}

static double gfm_field(const mxArray *s, const char *name, double dflt, int *missing) {
  mxArray *f = mxGetField(s, 0, name);
  if (!f || mxIsEmpty(f)) { if (missing) *missing = 1; return dflt; }
  return mxGetScalar(f);
}

static int gfm_params(const mxArray *s, gf_params *p) {
  int miss = 0, dummy = 0;
  if (!mxIsStruct(s)) return -1;
  p->maxArOrderLimit = gfm_field(s, "maxArOrderLimit", 0, &miss);
  p->maxCorrelationWindowXFactor = gfm_field(s, "maxCorrelationWindowXFactor", 0, &miss);
  p->maxDetrendPolyOrder = gfm_field(s, "maxDetrendPolyOrder", 0, &miss);
  p->gapFillModeIsAddBackPredictionError = gfm_field(s, "gapFillModeIsAddBackPredictionError", 0, &miss) != 0;
  p->madXFactor = gfm_field(s, "madXFactor", 0, &miss);
  p->cadenceDurationInMinutes = gfm_field(s, "cadenceDurationInMinutes", 29.4244, &dummy);
  p->giantTransitPolyFitChunkLengthInHours = gfm_field(s, "giantTransitPolyFitChunkLengthInHours", 0, &miss);
  p->arAutoCorrelationThreshold = gfm_field(s, "arAutoCorrelationThreshold", 0, &miss);
  p->maxGiantTransitDurationInHours = gfm_field(s, "maxGiantTransitDurationInHours", 0, &miss);
  return miss ? -1 : 0;
}
#endif
