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
#include <string.h>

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
  /* the certified screening fold (KR_FOLD_SCREEN, default): its extrema and lags must equal the CPU
     reference's bit for bit (strict, as the GPT-6.3 review asked), on the random data and on the
     exact-tie / unique-extremum fixtures; KR_SCREEN_* tuning variants are checked the same way */
  {
    double ms4 = 0; int bad4 = 0;
    float *mx4 = (float *)malloc(np * 4), *mn4 = (float *)malloc(np * 4);
    kf_q *lx4 = (kf_q *)malloc(np * 8), *ln4 = (kf_q *)malloc(np * 8), *lnc = (kf_q *)malloc(np * 8);
    float *zz = (float *)calloc(n, 4), *ww = (float *)malloc(n * 4);
    for (int fx = 0; fx < 3; fx++) {
      const float *cc = c, *wv = w;
      if (fx >= 1) { memcpy(ww, w, n * 4); for (int32_t i = 0; i < n; i++) zz[i] = 0; if (fx == 2) { zz[777] = 50.0f; ww[777] = 1.0f; } cc = zz; wv = ww; }
      if (kf_fold_periods(cc, wv, n, pq, np, step, 3, mx, lx, mn, lnc, NULL, NULL, NULL, NULL)) { puts("cpu fold failed"); return 2; }
      if (kfg_fold_periods_screen(cc, wv, n, pq, np, step, 3, mx4, lx4, mn4, ln4, NULL, NULL, NULL, NULL, &ms4)) { puts("screen fold failed"); return 2; }
      for (int32_t p = 0; p < np; p++)
        if (memcmp(&mx4[p], &mx[p], 4) || memcmp(&mn4[p], &mn[p], 4) || lx4[p] != lx[p] || ln4[p] != lnc[p]) {
          if (bad4 < 5) fprintf(stderr, "screen mismatch fixture %d p %d: max %a/%a min %a/%a lags %lld/%lld %lld/%lld\n", fx, p,
                                (double)mx[p], (double)mx4[p], (double)mn[p], (double)mn4[p], (long long)lx[p], (long long)lx4[p],
                                (long long)lnc[p], (long long)ln4[p]);
          bad4++;
        }
    }
    printf("fold gpu check: screening fold vs CPU, bitwise (3 fixtures): %d periods differ, %.1f ms\n", bad4, ms4);
    if (bad4 && !(getenv("KR_FOLD_SCREEN") && !atoi(getenv("KR_FOLD_SCREEN")))) return 1;   /* a gate whenever the search uses it (default) */
  }
  /* period-tiled screen (KR_SCREEN_TILE; checked whenever the variable is set, 0 included as the untiled
     baseline): kr_search-like dense grids with a unit and a fractional phase step, locally unsorted
     periods, a duplicate, periods with exactly min_ses and with fewer than min_ses events, and a partial
     last tile; extrema and lags bitwise against the CPU reference */
  if (getenv("KR_SCREEN_TILE")) {
    const int32_t ne = 30000;
    int32_t nq = 0, cap = 20000; kf_q *pe = (kf_q *)malloc(cap * sizeof(kf_q));
    for (double P = 150.0; P < 16000.0 && nq < cap - 2;) {
      pe[nq++] = kf_to_q(P);
      double nT = ceil(ne / P), dP = fmin(30.0 / nT, 3.0);
      P += dP;
    }
    uint64_t r = 12345;
    for (int s = 0; s < 60; s++) {                     /* local swaps: unsorted tiles */
      r = r * 6364136223846793005ull + 1442695040888963407ull; int32_t a = (int32_t)((r >> 33) % (uint64_t)(nq - 4));
      r = r * 6364136223846793005ull + 1442695040888963407ull; int32_t b = a + 1 + (int32_t)((r >> 33) % 3);
      kf_q x = pe[a]; pe[a] = pe[b]; pe[b] = x;
    }
    pe[nq] = pe[100]; nq++;                            /* duplicate */
    if (nq % 16 == 0) nq--;                            /* partial last tile */
    pe[nq++] = kf_to_q(ne - 1.0);                      /* 2 events < min_ses */
    float *e1 = (float *)malloc(nq * 4), *e2 = (float *)malloc(nq * 4), *f1 = (float *)malloc(nq * 4), *f2 = (float *)malloc(nq * 4);
    kf_q *g1 = (kf_q *)malloc(nq * 8), *g2 = (kf_q *)malloc(nq * 8), *h1 = (kf_q *)malloc(nq * 8), *h2 = (kf_q *)malloc(nq * 8);
    const double steps[2] = {1.0, 0.4588};
    int bad6 = 0; double ms6 = 0, ms6t = 0;
    for (int si = 0; si < 2; si++) {
      const kf_q se = si == 0 ? step : kf_to_q(steps[si]);
      if (kf_fold_periods(c, w, ne, pe, nq, se, 3, e1, g1, f1, h1, NULL, NULL, NULL, NULL)) { puts("cpu fold failed (edge grid)"); return 2; }
      if (kfg_fold_periods_screen(c, w, ne, pe, nq, se, 3, e2, g2, f2, h2, NULL, NULL, NULL, NULL, &ms6)) { puts("screen fold failed (edge grid)"); return 2; }
      ms6t += ms6;
      for (int32_t p = 0; p < nq; p++)
        if (memcmp(&e1[p], &e2[p], 4) || memcmp(&f1[p], &f2[p], 4) || g1[p] != g2[p] || h1[p] != h2[p]) {
          if (bad6 < 5) fprintf(stderr, "edge mismatch step %g p %d P %.4f: max %a/%a min %a/%a lags %lld/%lld %lld/%lld\n", steps[si], p,
                                kf_from_q(pe[p]), (double)e1[p], (double)e2[p], (double)f1[p], (double)f2[p],
                                (long long)g1[p], (long long)g2[p], (long long)h1[p], (long long)h2[p]);
          bad6++;
        }
    }
    long long tb = 0, ub = 0; kfg_screen_tile_stats(&tb, &ub);
    printf("fold gpu check: screening fold edge grids (KR_SCREEN_TILE=%s, %d periods, steps 1 and 0.4588) vs CPU, bitwise: %d periods differ, %.1f ms\n",
           getenv("KR_SCREEN_TILE"), nq, bad6, ms6t);
    printf("fold gpu check: KR_SCREEN_TILE=%s: %lld screen batches tiled, %lld untiled\n", getenv("KR_SCREEN_TILE"), tb, ub);
    if (bad6) return 1;
  }
  /* ultra-short periods (more than 4096 transits per phase): the screen hands them to the exact GPU fold;
     its best MES must agree with the CPU's to the same tolerance as above */
  {
    int32_t ns = 0; kf_q *ps = (kf_q *)malloc(400 * sizeof(kf_q));
    for (double P = 8.0; P < 20.0 && ns < 400; P *= 1.003) ps[ns++] = kf_to_q(P);
    float *a1 = (float *)malloc(ns * 4), *a2 = (float *)malloc(ns * 4), *b1 = (float *)malloc(ns * 4), *b2 = (float *)malloc(ns * 4);
    kf_q *l1 = (kf_q *)malloc(ns * 8), *l2 = (kf_q *)malloc(ns * 8), *k2 = (kf_q *)malloc(ns * 8);
    double ms5 = 0; int bad5 = 0;
    if (kf_fold_periods(c, w, n, ps, ns, step, 3, a1, l1, b1, NULL, NULL, NULL, NULL, NULL)) { puts("cpu fold failed (short periods)"); return 2; }
    if (kfg_fold_periods_screen(c, w, n, ps, ns, step, 3, a2, l2, b2, k2, NULL, NULL, NULL, NULL, &ms5)) { puts("screen fold failed (short periods)"); return 2; }
    for (int32_t p = 0; p < ns; p++) {
      double tol = 2e-5 * fmax(1.0, fabs(a1[p]));
      if (fabs((double)a2[p] - a1[p]) > tol || fabs((double)b2[p] - b1[p]) > 2e-5 * fmax(1.0, fabs(b1[p]))) { bad5++; continue; }
      if (l2[p] != l1[p]) {                    /* near-tie? the CPU's MES at the GPU's lag must be the max too */
        double m = 0; kf_find_ses(c, w, n, ps[p], l2[p], idx, ses, n + 2, &m);
        if (fabs(m - a1[p]) > tol) bad5++;
      }
    }
    printf("fold gpu check: short periods (8-20 samples, up to %d transits): %d of %d beyond tolerance, %.1f ms\n", (int)(n / 8), bad5, ns, ms5);
    if (bad5) return 1;
  }
  printf("fold gpu check: %d periods; lean vs diagnostic GPU paths differ at %d; GPU vs CPU beyond tolerance at %d"
         " (near-ties resolved differently: %d; max relative MES difference %.2g); best P %.3f samples MES %.3f;"
         " kernels %.1f / %.1f ms\n", np, bad_paths, bad, ties, maxrel, pd[best], mx[best], ms2, ms3);
  return bad_paths || bad;
}
