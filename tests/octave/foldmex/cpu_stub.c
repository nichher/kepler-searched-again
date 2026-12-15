/* CPU stand-ins for the GPU folds (local test of fold_periods_gpu.c only): the kfold CPU reference. */
#include "kfold.h"
#include <stdlib.h>
int kfg_fold_periods_screen(const float *c, const float *n2, int32_t n, const kf_q *p, int32_t np, kf_q s, int32_t m,
  float *mx, kf_q *lx, float *mn, kf_q *ln, float *me, float *vf, const kf_hist_spec *hs, double *h, double *ms) {
  float *a = me ? me : malloc(np * 4), *b = vf ? vf : malloc(np * 4);
  int r = kf_fold_periods(c, n2, n, p, np, s, m, mx, lx, mn, ln, a, b, hs, h);
  if (!me) free(a); if (!vf) free(b); return r; }
int kfg_fold_periods(const float *c, const float *n2, int32_t n, const kf_q *p, int32_t np, kf_q s, int32_t m,
  float *mx, kf_q *lx, float *mn, kf_q *ln, float *me, float *vf, const kf_hist_spec *hs, double *h, double *ms) {
  return kf_fold_periods(c, n2, n, p, np, s, m, mx, lx, mn, ln, me, vf, hs, h); }
