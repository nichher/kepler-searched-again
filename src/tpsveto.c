/* tpsveto.c - NASA TPS per-detection vetoes (robust statistic, chi-square), see tpsveto.h. */
#include "tpsveto.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <float.h>

void tv_default_gf_params(gf_params *p) {   /* Q01-to-Q17 TPS pipeline report, gapFill parameter set */
  memset(p, 0, sizeof *p);
  p->maxArOrderLimit = 25; p->maxCorrelationWindowXFactor = 5; p->maxDetrendPolyOrder = 25;
  p->madXFactor = 10; p->cadenceDurationInMinutes = 29.4244; p->giantTransitPolyFitChunkLengthInHours = 72;
  p->arAutoCorrelationThreshold = 0.05; p->maxGiantTransitDurationInHours = 72;
  p->gapFillModeIsAddBackPredictionError = 1;
}

/* ------------------------------------------------------------------ random numbers for the fills */
typedef struct { uint64_t s; int have; double spare; } tv_rng_state;
static uint64_t xs(tv_rng_state *g) { uint64_t x = g->s; x ^= x >> 12; x ^= x << 25; x ^= x >> 27; g->s = x; return x * 0x2545F4914F6CDD1DULL; }
static double u01(tv_rng_state *g) { return ((xs(g) >> 11) + 0.5) * (1.0 / 9007199254740992.0); }
static int rng_randn1(gf_rng *r, double *out) {
  tv_rng_state *g = (tv_rng_state *)r->ctx;
  if (g->have) { g->have = 0; *out = g->spare; return 0; }
  double u = u01(g), v = u01(g), m = sqrt(-2 * log(u));
  g->spare = m * sin(2 * M_PI * v); g->have = 1; *out = m * cos(2 * M_PI * v);
  return 0;
}
static int rng_rand(gf_rng *r, double *out, int nrow, int ncol) {
  tv_rng_state *g = (tv_rng_state *)r->ctx;
  for (long i = 0; i < (long)nrow * ncol; i++) out[i] = u01(g);
  return 0;
}

/* ------------------------------------------------------------------ helpers */
static int cmp_d(const void *a, const void *b) { double x = *(const double *)a, y = *(const double *)b; return (x > y) - (x < y); }
static double median_of(const double *v, int n, double *scratch) {   /* MATLAB median (no NaN) */
  if (n <= 0) return NAN;
  memcpy(scratch, v, (size_t)n * sizeof(double));
  qsort(scratch, (size_t)n, sizeof(double), cmp_d);
  return n % 2 ? scratch[n / 2] : (scratch[n / 2 - 1] + scratch[n / 2]) / 2;
}
static double bisq(double u) { double v = 1 - u * u; return (fabs(u) < 1 ? 1.0 : 0.0) * (v * v); }
static double madsigma1(const double *r, int n, double *work) {   /* median(sort(|r|)) / 0.6745 (p = 1) */
  for (int i = 0; i < n; i++) work[i] = fabs(r[i]);
  qsort(work, (size_t)n, sizeof(double), cmp_d);
  double m = n % 2 ? work[n / 2] : (work[n / 2 - 1] + work[n / 2]) / 2;
  return m / 0.6745;
}

/* robustfit(x, y, [], [], 'off'): one regressor, no constant, bisquare (tune 4.685), as MATLAB's /
 * Octave statistics' statrobustfit; returns the final weights in w. 0 on success, -1 when n <= 1. */
static int robustfit1(const double *x, const double *y, int n, double *b_out, double *w, double *work) {
  if (n <= 1) return -1;
  const double tune = 4.685, D = sqrt(DBL_EPSILON);
  double sxx = 0, sxy = 0;
  for (int i = 0; i < n; i++) { sxx += x[i] * x[i]; sxy += x[i] * y[i]; }
  if (!(sxx > 0)) return -1;
  double b = sxy / sxx, b0 = 0;
  double *adj = work + n, *r = work + 2 * n;
  for (int i = 0; i < n; i++) { double h = x[i] * x[i] / sxx; if (h > 0.9999) h = 0.9999; adj[i] = 1 / sqrt(1 - h); w[i] = 1; }
  for (int iter = 0; iter < 50; iter++) {
    if (iter > 0 && !(fabs(b - b0) > D * fmax(fabs(b), fabs(b0)))) break;
    for (int i = 0; i < n; i++) r[i] = (y[i] - b * x[i]) * adj[i];
    double s = madsigma1(r, n, work);
    if (s == 0) s = 1;
    for (int i = 0; i < n; i++) w[i] = bisq(r[i] / (s * tune));
    b0 = b;
    double a = 0, c = 0;
    for (int i = 0; i < n; i++) { a += w[i] * x[i] * x[i]; c += w[i] * x[i] * y[i]; }
    b = a > 0 ? c / a : 0;
  }
  *b_out = b;
  return 0;
}

/* generate_trial_transit_pulse_train for the super-resolution indices idx (0-based) */
static void pulse_train(const double *p, int width, const int32_t *idx, int m, int n, double *train) {
  int st = width + 1, shift = width / 2 + 1;
  memset(train, 0, (size_t)n * sizeof(double));
  for (int j = 0; j < m; j++) {
    int pn = idx[j] % 3;                              /* index 3t+1 (1-based) -> pulse 1, 3t+2 -> 2, 3t+3 -> 3 */
    const double *pp = p + (size_t)pn * st;
    double nz[4096]; int L = 0;
    for (int i = 0; i < st && L < 4096; i++) if (pp[i] != 0) nz[L++] = pp[i];   /* jTrialPulse(jTrialPulse ~= 0) */
    long start = (long)(idx[j] / 3) - shift + 1;      /* 0-based first cadence */
    for (int i = 0; i < L; i++) { long c = start + i; if (c >= 0 && c < n) train[c] = nz[i]; }
  }
}

int tv_evaluate(const tv_star *S, double dur_h, const double *wc, const float *cf, const float *nf2,
                int64_t nsr, kf_q period, kf_q lag, double mes, tv_result *r) {
  memset(r, 0, sizeof *r);
  r->rs = r->chi2 = r->gof = r->chi2stat = r->gofstat = NAN;   /* not computed */
  int n = S->n, rc = -1;
  int64_t cap = (int64_t)((double)nsr / kf_from_q(period)) + 3;
  int32_t *idx = malloc((size_t)cap * sizeof(int32_t)), *vidx = malloc((size_t)cap * sizeof(int32_t));
  float *ses = malloc((size_t)cap * sizeof(float));
  double *trV = malloc((size_t)n * sizeof(double)), *trA = malloc((size_t)n * sizeof(double));
  unsigned char *intr = calloc((size_t)n, 1), *out2 = calloc((size_t)n, 1);
  double *flux2 = calloc((size_t)n, sizeof(double)), *fillv = calloc((size_t)n, sizeof(double));
  double *wf = malloc((size_t)n * sizeof(double)), *wm = calloc((size_t)n, sizeof(double));
  double *scratch = malloc((size_t)4 * (n + 8) * sizeof(double));
  double *w2 = NULL, *fills = NULL, *pulses = NULL;
  wh_layout lay; memset(&lay, 0, sizeof lay);
  wh_star st2; memset(&st2, 0, sizeof st2); int have_st2 = 0;
  if (!idx || !vidx || !ses || !trV || !trA || !intr || !out2 || !flux2 || !fillv || !wf || !wm || !scratch) goto done;
  double mchk = 0;
  int64_t ne = kf_find_ses(cf, nf2, (int32_t)nsr, period, lag, idx, ses, cap, &mchk);
  if (ne < 0) goto done;
  r->nses = (int)ne;
  int nv = 0; r->max_ses = -INFINITY; r->max_ses_idx = -1;
  for (int64_t j = 0; j < ne; j++) {
    if (ses[j] != 0) vidx[nv++] = idx[j];
    if (ses[j] > r->max_ses) { r->max_ses = ses[j]; r->max_ses_idx = idx[j]; }   /* [maxSes, ptr] = max(sesValues) */
  }
  r->ntr = nv;
  if (nv < S->minses) { r->stage = 0; rc = 0; goto done; }
  int width = wh_pulse_width(S->cph, dur_h), plen[3];
  if (width < 1 || width + 1 > 4096) goto done;
  pulses = malloc((size_t)3 * (width + 1) * sizeof(double));
  if (!pulses || wh_trial_pulses(width, pulses, plen)) goto done;
  pulse_train(pulses, width, vidx, nv, n, trV);
  pulse_train(pulses, width, idx, (int)ne, n, trA);
  /* assess_pulse_train_validity (on the valid-SES pulse train) */
  {
    int nch = 0, single = 0;
    for (int i = 0; i < n;) {
      if (trV[i] == 0) { i++; continue; }
      int a = i, nd = 0;
      while (i < n && trV[i] != 0) { nd += wc[i] != 1; i++; }
      nch++;
      if ((double)nd / (i - a) >= 0.5) single = 1;
    }
    r->fit_single = nch == S->minses && single;
    if (r->fit_single && !S->force) { r->stage = 1; rc = 0; goto done; }
  }
  /* padded in-transit indicator from all SES positions */
  {
    int npad = (int)ceil(width * 0.5); if (npad > 4) npad = 4;
    for (int i = 0; i < n;) {
      if (trA[i] == 0) { i++; continue; }
      int a = i; while (i < n && trA[i] != 0) i++;
      int s0 = a - npad < 0 ? 0 : a - npad, e0 = i - 1 + npad >= n ? n - 1 : i - 1 + npad;
      for (int c = s0; c <= e0; c++) intr[c] = 1;
    }
  }
  /* augment_outlier_vectors -> fill_outliers (per quarter, zero trend) -> remove_median */
  if (wh_layout_init(&lay, S->lab, n)) goto done;
  for (int i = 0; i < n; i++) out2[i] = (S->out[i] || intr[i]) && S->lab[i] != -1;
  {
    tv_rng_state g = {S->seed ? S->seed : 0x9E3779B97F4A7C15ULL, 0, 0};
    gf_rng rng = {rng_randn1, rng_rand, &g};
    double *ts = malloc((size_t)lay.F * sizeof(double)), *tso = malloc((size_t)lay.F * sizeof(double));
    double *tz = calloc((size_t)lay.F, sizeof(double)), *tro = malloc((size_t)lay.F * sizeof(double));
    unsigned char *gq = malloc((size_t)lay.F), *lg = malloc((size_t)lay.F);
    if (!ts || !tso || !tz || !tro || !gq || !lg) { free(ts); free(tso); free(tz); free(tro); free(gq); free(lg); goto done; }
    for (int q = 0; q < lay.nq; q++) {
      const int *ix = lay.idx + lay.off[q]; int len = lay.len[q], ng = 0;
      for (int i = 0; i < len; i++) { ts[i] = S->flux[ix[i]]; gq[i] = out2[ix[i]]; ng += gq[i]; }
      double med = median_of(ts, len, scratch);
      if (ng > 0) {
        gf_ivec ao = {0}; int tv = 0;
        int e = gf_fill_short_gaps(ts, gq, len, NULL, 0, 0, NULL, tz, 1, &S->gfp, &rng, tso, &ao, lg, NULL, tro, &tv);
        gf_iv_free(&ao);
        if (e < 0) {   /* port declined: linear interpolation between the nearest good cadences */
          for (int i = 0; i < len; i++) {
            if (!gq[i]) { tso[i] = ts[i]; continue; }
            int a = i - 1, b = i + 1;
            while (a >= 0 && gq[a]) a--;
            while (b < len && gq[b]) b++;
            tso[i] = a < 0 ? (b < len ? ts[b] : 0) : b >= len ? ts[a] : ts[a] + (ts[b] - ts[a]) * (i - a) / (double)(b - a);
          }
        }
        for (int i = 0; i < len; i++) if (gq[i]) fillv[ix[i]] = tso[i] - med;
      }
      for (int i = 0; i < len; i++) flux2[ix[i]] = ts[i] - med;
    }
    free(ts); free(tso); free(tz); free(tro); free(gq); free(lg);
  }
  {
    int nf2c = 0;
    for (int i = 0; i < n; i++) nf2c += out2[i];
    fills = malloc((size_t)(nf2c + 1) * sizeof(double));
    if (!fills) goto done;
    for (int i = 0, k = 0; i < n; i++) if (out2[i]) fills[k++] = fillv[i];
    if (wh_star_init(&st2, S->ctx, flux2, S->lab, n, out2, fills, nf2c)) goto done;
    have_st2 = 1;
  }
  int nb = wh_ctx_nbands(S->ctx), F = lay.F, nq = lay.nq;
  w2 = malloc((size_t)F * nb * nq * sizeof(double));
  if (!w2 || wh_whitening_coefficients(&st2, wh_variance_window(width, S->var_win_x), w2)) goto done;
  /* robust statistic */
  if (wh_whitened_flux(&st2, w2, wf)) goto done;
  {
    double *qi = malloc((size_t)F * sizeof(double)), *qo = malloc((size_t)F * sizeof(double));
    if (!qi || !qo) { free(qi); free(qo); goto done; }
    for (int q = 0; q < nq; q++) {
      const int *ix = lay.idx + lay.off[q]; int len = lay.len[q], any = 0;
      for (int i = 0; i < len; i++) { qi[i] = trV[ix[i]]; any |= qi[i] != 0; }
      if (!any) continue;                             /* whitening of zeros is zero */
      if (wh_whiten_quarter(&st2, w2, q, qi, 1, qo)) { free(qi); free(qo); goto done; }
      for (int i = 0; i < len; i++) wm[ix[i]] = qo[i];
    }
    free(qi); free(qo);
  }
  {
    int m = 0;
    double *xx = scratch, *yy = scratch + (n + 8), *ww = scratch + 2 * (n + 8);
    double *work = malloc((size_t)3 * (n + 8) * sizeof(double));
    if (!work) goto done;
    for (int i = 0; i < n; i++) {
      double f = wf[i] * wc[i], mm = wm[i] * wc[i];
      if (trV[i] != 0 && fabs(f) > sqrt(DBL_EPSILON)) { xx[m] = mm; yy[m] = f; m++; }
    }
    double b = 0, rs = 0;
    if (robustfit1(xx, yy, m, &b, ww, work) == 0) {
      double num = 0, den = 0;
      for (int i = 0; i < m; i++) { num += xx[i] * yy[i] * ww[i]; den += xx[i] * xx[i] * ww[i]; }
      rs = num / sqrt(den);
      if (isnan(rs)) rs = 0;
    }
    free(work);
    r->rs = rs; r->stage = 2;
  }
  if (!(r->rs >= S->rs_thr) && !S->force) { rc = 0; goto done; }
  /* chi-square: compute_single_pulse_statistics_time_domain per transit (the transit's contiguous
     in-transit cadences of the valid-SES pulse train) */
  {
    double *qi = malloc((size_t)F * sizeof(double)), *qs = malloc((size_t)F * sizeof(double));
    double *xo = malloc((size_t)F * sizeof(double)), *so = malloc((size_t)F * sizeof(double));
    int *qof = malloc((size_t)n * sizeof(int)), *pos = malloc((size_t)n * sizeof(int));
    double *cc = malloc((size_t)(n + 1) * sizeof(double)), *cn = malloc((size_t)(n + 1) * sizeof(double));
    if (!qi || !qs || !xo || !so || !qof || !pos || !cc || !cn) { free(qi); free(qs); free(xo); free(so); free(qof); free(pos); free(cc); free(cn); goto done; }
    for (int i = 0; i < n; i++) qof[i] = -1;
    for (int q = 0; q < nq; q++) for (int i = 0; i < lay.len[q]; i++) { qof[lay.idx[lay.off[q] + i]] = q; pos[lay.idx[lay.off[q] + i]] = i; }
    double xx = 0, xs_ = 0, ss = 0; long ngw = 0; int nt = 0;
    for (int i = 0; i < n;) {
      if (trV[i] == 0) { i++; continue; }
      int a = i; while (i < n && trV[i] != 0) i++;
      int b = i - 1;                                  /* this transit: cadences a..b */
      double sc = 0, sn = 0;
      /* quarters touched by this transit (cadences outside quarters whiten to 0) */
      for (int q = 0; q < nq; q++) {
        int touch = 0;
        for (int c = a; c <= b; c++) if (qof[c] == q) { touch = 1; break; }
        if (!touch) continue;
        const int *ix = lay.idx + lay.off[q]; int len = lay.len[q];
        for (int k = 0; k < len; k++) {
          int c = ix[k];
          int other = trV[c] != 0 && (c < a || c > b);
          qi[k] = (other && out2[c]) ? fillv[c] : flux2[c];
          qs[k] = (c >= a && c <= b) ? trV[c] : 0.0;
        }
        if (wh_whiten_quarter(&st2, w2, q, qi, 0, xo) || wh_whiten_quarter(&st2, w2, q, qs, 1, so)) {
          free(qi); free(qs); free(xo); free(so); free(qof); free(pos); free(cc); free(cn); goto done;
        }
        for (int c = a; c <= b; c++) if (qof[c] == q) { cc[c] = xo[pos[c]]; cn[c] = so[pos[c]]; }
      }
      for (int c = a; c <= b; c++) {
        double x = qof[c] >= 0 ? cc[c] : 0.0, s = qof[c] >= 0 ? cn[c] : 0.0, w = wc[c];
        double corr = x * s * w, nrm = w == 0 ? 0.0 : s * s;
        double xt = x * w, stt = w == 0 ? 0.0 : s;
        sc += corr; sn += nrm;
        if (xt != -1) { xx += xt * xt; xs_ += xt * stt; ss += stt * stt; }   /* xTimeDomain(xTimeDomain ~= -1) */
        ngw += w != 0;
      }
      cc[nt] = sc; cn[nt] = sn; nt++;               /* reuse the front of cc/cn for per-transit sums (nt <= a) */
    }
    double N = 0, Z = 0, chi2 = 0;
    for (int j = 0; j < nt; j++) N += cn[j];
    for (int j = 0; j < nt; j++) Z += cc[j] / sqrt(N);
    for (int j = 0; j < nt; j++) { double z = cc[j] / sqrt(N), qj = cn[j] / N, d = z - qj * Z; chi2 += d * d / qj; }
    const double eps = 0.04;
    r->chi2 = chi2;
    r->chi2dof = nv - 1 + eps * (2 - eps) / ((1 - eps) * (1 - eps)) * Z * Z;
    r->gof = xx - (ss > 0 ? xs_ * xs_ / ss : NAN);
    r->gofdof = (double)ngw - 1;
    r->chi2stat = mes / sqrt(r->chi2 / r->chi2dof);
    r->gofstat = mes / sqrt(r->gof / r->gofdof);
    r->stage = 3;
    r->pass = r->chi2stat >= S->chi2_thr && r->gofstat >= S->gof_thr && r->rs >= S->rs_thr && !r->fit_single;
    free(qi); free(qs); free(xo); free(so); free(qof); free(pos); free(cc); free(cn);
  }
  rc = 0;
done:
  if (rc) r->stage = -1;
  if (have_st2) wh_star_free(&st2);
  wh_layout_free(&lay);
  free(idx); free(vidx); free(ses); free(trV); free(trA); free(intr); free(out2); free(flux2); free(fillv);
  free(wf); free(wm); free(scratch); free(w2); free(fills); free(pulses);
  return rc;
}
