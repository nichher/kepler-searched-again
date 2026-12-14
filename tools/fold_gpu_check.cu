/* fold_gpu_check: the GPU fold (the search's lean path and the diagnostic path) against the CPU
 * reference kf_fold_periods on synthetic single-event statistics with zero-weight runs and an
 * injected transit train. Passes (exit 0) when, for every trial period, the two GPU paths agree
 * bit for bit on max/min MES and lags, and the GPU's best MES agrees with the CPU's to 2e-5
 * (relative, at least 2e-5 absolute) at a lag whose CPU MES is within that tolerance of the CPU
 * maximum (a near-tie may resolve differently in float32). Run on every pod before it searches. */
#include "../src/kfold.h"
#include "../src/kfold_cuda.h"
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

static uint64_t st = 0x9E3779B97F4A7C15ull;
static double urand(void) { st ^= st << 13; st ^= st >> 7; st ^= st << 17; return (double)(st >> 11) / 9007199254740992.0; }
static double grand(void) { double u = urand() + 1e-300, v = urand(); return sqrt(-2 * log(u)) * cos(6.283185307179586 * v); }

int main(void) {
  const int32_t n = 60000;
  float *c = (float *)malloc(n * 4), *w = (float *)malloc(n * 4);
  for (int32_t i = 0; i < n; i++) { w[i] = (float)(1.0 + 0.2 * urand()); c[i] = (float)(grand() * sqrt(w[i])); }
  for (int r = 0; r < 40; r++) {                       /* zero-weight runs, as de-emphasis and masks */
    int32_t a = (int32_t)(urand() * n), len = 3 + (int32_t)(urand() * 200);
    for (int32_t i = a; i < a + len && i < n; i++) { c[i] = 0; w[i] = 0; }
  }
  for (double t = 517.3; t < n; t += 1234.567)          /* a transit train, MES about 15 */
    for (int d = -1; d <= 1; d++) { int32_t i = (int32_t)lround(t) + d; if (i >= 0 && i < n && w[i] > 0) c[i] += 0.9f * w[i]; }
  int32_t np = 0; kf_q *pq = (kf_q *)malloc(4000 * sizeof(kf_q)); double *pd = (double *)malloc(4000 * sizeof(double));
  for (double P = 100.0; P < 20000.0 && np < 4000; P *= 1.002) { pd[np] = P; pq[np++] = kf_to_q(P); }
  const kf_q step = kf_to_q(1.0);
  float *mx = (float *)malloc(np * 4), *mn = (float *)malloc(np * 4), *mx2 = (float *)malloc(np * 4), *mn2 = (float *)malloc(np * 4);
  float *mx3 = (float *)malloc(np * 4), *mn3 = (float *)malloc(np * 4), *me3 = (float *)malloc(np * 4), *vf3 = (float *)malloc(np * 4);
  kf_q *lx = (kf_q *)malloc(np * 8), *lx2 = (kf_q *)malloc(np * 8), *lx3 = (kf_q *)malloc(np * 8), *ln3 = (kf_q *)malloc(np * 8);
  if (kf_fold_periods(c, w, n, pq, np, step, 3, mx, lx, mn, NULL, NULL, NULL, NULL, NULL)) { puts("cpu fold failed"); return 2; }
  double ms2 = 0, ms3 = 0;
  if (kfg_fold_periods(c, w, n, pq, np, step, 3, mx2, lx2, mn2, NULL, NULL, NULL, NULL, NULL, &ms2)) { puts("gpu lean fold failed"); return 2; }
  if (kfg_fold_periods(c, w, n, pq, np, step, 3, mx3, lx3, mn3, ln3, me3, vf3, NULL, NULL, &ms3)) { puts("gpu diag fold failed"); return 2; }
  int bad_paths = 0, bad = 0, ties = 0; int32_t best = 0; double maxrel = 0;
  int32_t *idx = (int32_t *)malloc((n + 2) * 4); float *ses = (float *)malloc((n + 2) * 4);
  for (int32_t p = 0; p < np; p++) {
    if (mx2[p] != mx3[p] || lx2[p] != lx3[p] || mn2[p] != mn3[p]) bad_paths++;
    double tol = 2e-5 * fmax(1.0, fabs(mx[p])), rel = fabs((double)mx2[p] - mx[p]) / fmax(1.0, fabs(mx[p]));
    if (rel > maxrel) maxrel = rel;
    if (fabs((double)mx2[p] - mx[p]) > tol) { bad++; continue; }
    if (lx2[p] != lx[p]) {                       /* near-tie? CPU MES at the GPU's lag must be the max too */
      double m = 0; kf_find_ses(c, w, n, pq[p], lx2[p], idx, ses, n + 2, &m);
      if (fabs(m - mx[p]) > tol) bad++; else ties++;
    }
    if (mx[p] > mx[best]) best = p;
  }
  /* exact ties: all-zero correlation makes every phase MES 0, so both extrema must sit at lag 0
     (smallest lag, as the CPU's phase order); a single injected event gives a unique maximum */
  int bad_ties = 0;
  {
    float *z = (float *)calloc(n, 4);
    if (kf_fold_periods(z, w, n, pq, np, step, 3, mx, lx, mn, NULL, NULL, NULL, NULL, NULL)
        || kfg_fold_periods(z, w, n, pq, np, step, 3, mx2, lx2, mn2, lx3, NULL, NULL, NULL, NULL, &ms2)) { puts("tie fold failed"); return 2; }
    for (int32_t p = 0; p < np; p++) if (lx2[p] != lx[p] || lx2[p] != 0 || lx3[p] != 0) bad_ties++;
    for (int32_t i = 0; i < n; i++) z[i] = 0; z[777] = 50.0f * w[777] + 1.0f; if (w[777] == 0) w[777] = 1.0f;
    if (kf_fold_periods(z, w, n, pq, np, step, 3, mx, lx, mn, NULL, NULL, NULL, NULL, NULL)
        || kfg_fold_periods(z, w, n, pq, np, step, 3, mx2, lx2, mn2, NULL, NULL, NULL, NULL, NULL, &ms2)) { puts("tie fold failed"); return 2; }
    for (int32_t p = 0; p < np; p++) if (lx2[p] != lx[p]) bad_ties++;
    free(z);
  }
  printf("fold gpu check: exact-tie and unique-extremum lags differing from the CPU: %d\n", bad_ties);
  if (bad_ties) return 1;
  /* the certified screening fold (KR_FOLD_SCREEN): must give the CPU's extrema, lags included */
  {
    double ms4 = 0; int bad4 = 0; double rel4 = 0;
    float *mx4 = (float *)malloc(np * 4), *mn4 = (float *)malloc(np * 4); kf_q *lx4 = (kf_q *)malloc(np * 8);
    if (kf_fold_periods(c, w, n, pq, np, step, 3, mx, lx, mn, NULL, NULL, NULL, NULL, NULL)) { puts("cpu fold failed"); return 2; }
    if (kfg_fold_periods_screen(c, w, n, pq, np, step, 3, mx4, lx4, mn4, NULL, NULL, NULL, NULL, NULL, &ms4)) { puts("screen fold failed"); return 2; }
    for (int32_t p = 0; p < np; p++) {
      double r = fabs((double)mx4[p] - mx[p]) / fmax(1.0, fabs(mx[p])); if (r > rel4) rel4 = r;
      if (lx4[p] != lx[p] || r > 1e-6 || fabs((double)mn4[p] - mn[p]) > 1e-6 * fmax(1.0, fabs(mn[p]))) bad4++;
    }
    printf("fold gpu check: screening fold vs CPU: %d periods differ (max relative MES difference %.2g), %.1f ms\n", bad4, rel4, ms4);
    if (bad4 && !(getenv("KR_FOLD_SCREEN") && !atoi(getenv("KR_FOLD_SCREEN")))) return 1;   /* a gate whenever the search uses it (default) */
  }
  printf("fold gpu check: %d periods; lean vs diagnostic GPU paths differ at %d; GPU vs CPU beyond tolerance at %d"
         " (near-ties resolved differently: %d; max relative MES difference %.2g); best P %.3f samples MES %.3f;"
         " kernels %.1f / %.1f ms\n", np, bad_paths, bad, ties, maxrel, pd[best], mx[best], ms2, ms3);
  return bad_paths || bad;
}
