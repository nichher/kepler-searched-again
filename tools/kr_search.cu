/* kr_search: the per-star search after NASA's quarter stitching, in C/CUDA.
 * Input: a directory written by tests/octave/pilot/stitch_dump.m (post-haircut flux, whitening and
 * de-emphasis inputs). Steps, each mirroring NASA's TPS (DR25 configuration):
 *   1. whitening + hi-res correlation/normalization for every trial duration (src/whiten.c, the
 *      port of compute_cdpp_time_series' per-duration work);
 *   2. detect_pixel_sensitivity_dropouts' dropout / flare statistics (step pulses through the same
 *      whitening). DR25's pixelSensitivityDropoutThreshold is 1e6, so a dropout or flare can only
 *      be flagged where a statistic exceeds 1e6; the star is then reported (status "dropout-check")
 *      for NASA's Octave path instead of porting the rest of that routine;
 *   3. initialize_deemphasis_weights -> populate_deemphasis_weight -> apply_deemphasis_weights;
 *   4. the fold over NASA's period grid (GPU kfold), as tools/fold_star.cu.
 * Usage: kr_search <dump dir> [threshold]   env KR_DUMP_FOLD=dir: also write the fold inputs.
 * Output lines: fold / peak / best as tools/fold_star.cu, then
 *   star <kic> <status> whiten_s <s> fold_s <s> max_dropout_stat <x> max_flare_stat <x> */
#include "../src/kfold.h"
#include "../src/whiten.h"
#ifndef FOLD_CPU
#include "../src/kfold_cuda.h"
#endif
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <time.h>

static double now_s(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }

static double *read_f64(const char *dir, const char *name, long *n) {
  char p[1024];
  snprintf(p, sizeof p, "%s/%s", dir, name);
  FILE *f = fopen(p, "rb");
  if (!f) { fprintf(stderr, "missing %s\n", p); exit(2); }
  fseek(f, 0, SEEK_END); long b = ftell(f); rewind(f);
  *n = b / 8;
  double *x = (double *)malloc((size_t)(*n > 0 ? *n : 1) * sizeof(double));
  if (*n && fread(x, 8, *n, f) != (size_t)*n) { fprintf(stderr, "short read %s\n", p); exit(2); }
  fclose(f);
  return x;
}

/* compute_search_periods.m with DR25 parameters (as tools/bench_gpu.cu; validated in gate 3a) */
static double *grid(double dur_h, double cph, int32_t sr, double rho, int32_t n_lc, int32_t n_sr, double *step,
                    int32_t *np) {
  const double cpd = cph * 24.0, dur_cad = dur_h * cph * sr;
  double minP = fmax((dur_h / 24.0) / 0.16, 0.5) * cpd * sr;
  double maxP = fmin(pow((dur_h / 24.0) / 0.01696, 3), (ceil(n_lc / 2.0) - 1.0) / cpd) * cpd * sr;
  double maxSep = 4.0 * (1.0 - rho) * dur_cad;
  *step = fmin((1.0 - rho) * dur_cad, 1.0);
  int32_t cap = 1 << 21, k = 0;
  double *p = (double *)malloc(cap * sizeof(double));
  for (double P = minP; P <= maxP && k < cap;) {
    p[k++] = P;
    double nT = ceil((double)n_sr / P), dP = fmin(maxSep / nT, 1.0);
    if (dP == 1.0 && P < ceil(P)) P = ceil(P); else P += dP;
  }
  *np = k;
  return p;
}

/* ---------------------------------------------------------------- de-emphasis (NASA TPS m-files) */

/* set_deemphasis_parameter(locations, K, n): locations as [start end] rows (1-based) */
static void set_deemphasis_parameter(const int *st, const int *en, int nreg, double K, int n, double *out) {
  for (int i = 0; i < n; i++) out[i] = 1.0;
  if (nreg == 0) return;
  /* deemphasisRampEarly = 1:-stepSize:stepSize as an Octave range: base + i*inc, last clamped */
  double s = 1 / K, inc = -s;
  int m = (int)floor((s - 1) / inc + 1 + 3 * 2.220446049250313e-16 * fmax(1, fabs((s - 1) / inc)));
  if (m < 0) m = 0;
  double *early = (double *)malloc((size_t)(m > 0 ? m : 1) * sizeof(double));
  for (int i = 0; i < m; i++) early[i] = 1 + i * inc;
  if (m > 1 && early[m - 1] < s) early[m - 1] = s;
  int Ki = (int)K;
  for (int r = 0; r < nreg; r++) {
    int a = st[r], b = en[r];
    for (int i = a; i <= b; i++) out[i - 1] = 0;                       /* min over regions */
    int nE = a - 1 < Ki ? a - 1 : Ki;
    for (int k = 0; k < nE; k++) {                                       /* rampEarly(K-nE+1:end) */
      double v = early[Ki - nE + k];
      int c = a - nE + k;
      if (v < out[c - 1]) out[c - 1] = v;
    }
    int nL = n - b < Ki ? n - b : Ki;
    for (int k = 0; k < nL; k++) {                                       /* rampLate(1:nL) = fliplr */
      double v = early[m - 1 - k];
      int c = b + 1 + k;
      if (v < out[c - 1]) out[c - 1] = v;
    }
  }
  free(early);
}

static int cmp_int(const void *a, const void *b) { int x = *(const int *)a, y = *(const int *)b; return (x > y) - (x < y); }

/* initialize_deemphasis_weights + populate_deemphasis_weight: final low-res parameter dp[n] */
static void deemphasis(double *dp, int n, const double *gap, long ngap, const double *fill, long nfill,
                       const double *outl, long nout, const double *pos, long npos, const double *disc, long ndisc,
                       int disc_rows, double tweakK, double longK, double maxShortGap) {
  /* collect_cadences_to_deemphasize: dp(unique(all filled)) = 0, then min with the discontinuity ramps */
  const double *srcs[4] = {gap, fill, outl, pos};
  long ns[4] = {ngap, nfill, nout, npos};
  for (int k = 0; k < 4; k++) for (long i = 0; i < ns[k]; i++) { long c = (long)srcs[k][i]; if (c >= 1 && c <= n) dp[c - 1] = 0; }
  double *tmp = (double *)malloc((size_t)n * sizeof(double));
  if (ndisc > 0) {
    /* set_deemphasis_parameter([d d], ...): one row per discontinuity when d is a column; a row
       vector d makes the single row [d(1) d(2)] (NASA's code, reproduced) */
    int nr = disc_rows ? (int)ndisc : 1;
    int *a = (int *)malloc(nr * sizeof(int)), *b = (int *)malloc(nr * sizeof(int));
    for (int r = 0; r < nr; r++) {
      if (disc_rows) { a[r] = (int)disc[r]; b[r] = (int)disc[r]; }
      else { a[r] = (int)disc[0]; b[r] = (int)(ndisc > 1 ? disc[1] : disc[0]); }
    }
    set_deemphasis_parameter(a, b, nr, tweakK, n, tmp);
    for (int i = 0; i < n; i++) if (tmp[i] < dp[i] || isnan(dp[i])) dp[i] = tmp[i];
    free(a); free(b);
  }
  /* update_deemphasis_parameter_for_long_gaps */
  int *gs = (int *)malloc((size_t)n * sizeof(int)), *ge = (int *)malloc((size_t)n * sizeof(int)), ng = 0;
  for (int i = 0; i < n;) {
    if (dp[i] != 0) { i++; continue; }
    int j = i;
    while (j + 1 < n && dp[j + 1] == 0) j++;
    if (j - i + 1 > maxShortGap) { gs[ng] = i + 1; ge[ng] = j + 1; ng++; }
    i = j + 1;
  }
  if (ng > 0) {
    int Kl = (int)longK;
    double *dummy = (double *)malloc((size_t)(Kl + 2) * sizeof(double));
    int da = Kl + 1, db = Kl + 2;
    set_deemphasis_parameter(&da, &db, 1, longK, Kl + 2, dummy);
    double mn = INFINITY;
    for (int i = 0; i < Kl + 2; i++) if (dummy[i] != 0 && dummy[i] < mn) mn = dummy[i];
    free(dummy);
    int *ka = (int *)malloc(ng * sizeof(int)), *kb = (int *)malloc(ng * sizeof(int)), nk = 0;
    for (int g = 0; g < ng; g++) {
      int s0 = gs[g], e0 = ge[g], need = 0;
      if (!(s0 == 1 && e0 == n)) {
        if (s0 == 1) need = dp[e0] > mn;
        else if (e0 == n) need = dp[s0 - 2] > mn;
        else need = (dp[e0] > mn) | (dp[s0 - 2] > mn);
      }
      if (need) { ka[nk] = s0; kb[nk] = e0; nk++; }
    }
    if (nk) {
      set_deemphasis_parameter(ka, kb, nk, longK, n, tmp);
      for (int i = 0; i < n; i++) if (tmp[i] < dp[i] || isnan(dp[i])) dp[i] = tmp[i];
    }
    free(ka); free(kb);
  }
  free(gs); free(ge); free(tmp);
}

static double to_weight(double p) { return p + (1 - p) * (1 - exp(-2 * p)); }

int main(int argc, char **argv) {
  if (argc < 2) { fprintf(stderr, "usage: %s dumpdir [threshold]\n", argv[0]); return 2; }
  const char *dir = argv[1];
  double thr = argc > 2 ? atof(argv[2]) : 7.1;
  char path[1024], key[64], line[512];
  snprintf(path, sizeof path, "%s/meta.txt", dir);
  FILE *m = fopen(path, "r");
  if (!m) { perror(path); return 2; }
  long kic = 0; int ncad = 0, sr = 3, minses = 3, disc_r = 0, disc_c = 0;
  double cph = 0, cpd = 0, t0 = 0, rho = 0.95, tweak = 12, safemode = 2, maxar = 25, corrx = 5, dthr = 1e6, varx = 7;
  while (fgets(line, sizeof line, m)) {
    if (sscanf(line, "%63s", key) != 1) continue;
    if (!strcmp(key, "kic")) sscanf(line, "%*s %ld", &kic);
    else if (!strcmp(key, "ncad")) sscanf(line, "%*s %d", &ncad);
    else if (!strcmp(key, "sr")) sscanf(line, "%*s %d", &sr);
    else if (!strcmp(key, "cph")) sscanf(line, "%*s %lf", &cph);
    else if (!strcmp(key, "cpd")) sscanf(line, "%*s %lf", &cpd);
    else if (!strcmp(key, "t0mjd")) sscanf(line, "%*s %lf", &t0);
    else if (!strcmp(key, "minses")) sscanf(line, "%*s %d", &minses);
    else if (!strcmp(key, "rho")) sscanf(line, "%*s %lf", &rho);
    else if (!strcmp(key, "tweak_cad")) sscanf(line, "%*s %lf", &tweak);
    else if (!strcmp(key, "safemode_days")) sscanf(line, "%*s %lf", &safemode);
    else if (!strcmp(key, "max_ar_order")) sscanf(line, "%*s %lf", &maxar);
    else if (!strcmp(key, "max_corr_win_x")) sscanf(line, "%*s %lf", &corrx);
    else if (!strcmp(key, "dropout_thr")) sscanf(line, "%*s %lf", &dthr);
    else if (!strcmp(key, "var_win_x")) sscanf(line, "%*s %lf", &varx);
    else if (!strcmp(key, "disc_shape")) sscanf(line, "%*s %d %d", &disc_r, &disc_c);
  }
  fclose(m);
  if (sr != 3 || !ncad || !cph) { fprintf(stderr, "%ld: unsupported meta\n", kic); return 2; }
  long n, nl, no, nf, np_, ng, nfi, nou, nd, ndp, ndur;
  double *flux = read_f64(dir, "flux.f64", &n), *qlab = read_f64(dir, "qlabel.f64", &nl);
  double *oind = read_f64(dir, "outind.f64", &no), *ofill = read_f64(dir, "outfill.f64", &nf);
  double *pos = read_f64(dir, "posout.f64", &np_), *gap = read_f64(dir, "gapidx.f64", &ng);
  double *fill = read_f64(dir, "fillidx.f64", &nfi), *outl = read_f64(dir, "outidx.f64", &nou);
  double *disc = read_f64(dir, "discidx.f64", &nd), *dp0 = read_f64(dir, "deemph0.f64", &ndp);
  double *durs = read_f64(dir, "durations.f64", &ndur);
  if (n != ncad || nl != n || no != n || ndp != n) { fprintf(stderr, "%ld: inconsistent inputs\n", kic); return 2; }
  int *lab = (int *)malloc(n * sizeof(int));
  unsigned char *out = (unsigned char *)malloc(n);
  for (long i = 0; i < n; i++) { lab[i] = (int)qlab[i]; out[i] = oind[i] != 0; }
  double tw0 = now_s();
  wh_layout lay;
  if (wh_layout_init(&lay, lab, (int)n)) { fprintf(stderr, "%ld: layout failed\n", kic); return 1; }
  wh_ctx *ctx = wh_ctx_new(lay.F, wh_daub12, WH_FILTER_LEN);
  wh_star st;
  if (!ctx || wh_star_init(&st, ctx, flux, lab, (int)n, out, ofill, (int)nf)) { fprintf(stderr, "%ld: whitening init failed\n", kic); return 1; }
  int nb = wh_ctx_nbands(ctx), nq = lay.nq, F = lay.F;
  /* de-emphasis weights (independent of the trial duration with DR25's inputs) */
  double *dp = (double *)malloc(n * sizeof(double));
  memcpy(dp, dp0, n * sizeof(double));
  deemphasis(dp, (int)n, gap, ng, fill, nfi, outl, nou, pos, np_, disc, nd, disc_c == 1 || nd <= 1, tweak,
             round(cpd * safemode), corrx * maxar);
  float *wsr = (float *)malloc((size_t)3 * n * sizeof(float));
  double *wsr_d = (double *)malloc((size_t)3 * n * sizeof(double));
  for (long i = 0; i < n; i++) { double w = to_weight(dp[i]); for (int j = 0; j < 3; j++) wsr_d[3 * i + j] = w; }
  double *w = (double *)malloc((size_t)F * nb * nq * sizeof(double));
  double *ch = (double *)malloc((size_t)3 * n * sizeof(double)), *nh = (double *)malloc((size_t)3 * n * sizeof(double));
  double *c1 = (double *)malloc(n * sizeof(double)), *n1 = (double *)malloc(n * sizeof(double));
  double *pulse = (double *)malloc(4096 * sizeof(double));
  float *cf = (float *)malloc((size_t)3 * n * sizeof(float)), *nf2 = (float *)malloc((size_t)3 * n * sizeof(float));
  double maxdrop = 0, maxflare = 0, best_mes = -1, best_p = 0, best_e = 0, best_d = 0, fold_s = 0;
  int status_ok = 1, n_invalid = 0;
  const char *dumpdir = getenv("KR_DUMP_FOLD");
  for (long k = 0; k < ndur; k++) {
    double dur = durs[k];
    int width = wh_pulse_width(cph, dur), vw = wh_variance_window(width, varx);
    if (wh_whitening_coefficients(&st, vw, w)) { fprintf(stderr, "%ld: whitening failed\n", kic); return 1; }
    int bad = wh_hires(&st, w, width, ch, nh);
    /* dropout (+) and flare (-) step statistics, max over the three sub-cadence phases */
    int L = width, half = L / 2, shift = L / 2 + 1;
    if (L + 1 > 4096) { fprintf(stderr, "%ld: pulse too long\n", kic); return 1; }
    for (int sign = 1; sign >= -1; sign -= 2) {
      for (int j = 0; j < 3; j++) {
        double mid = j == 0 ? 0.0 : (j == 1 ? 1.0 / 3 : 2 * (1.0 / 3));
        for (int i = 0; i < L; i++) pulse[i] = i < half ? 1.0 : (i == half ? mid : 0.0);
        if (sign < 0) for (int i = 0; i < L; i++) pulse[i] = -1. * pulse[i];
        wh_statistics(&st, w, pulse, L, shift, c1, n1);
        for (long i = 0; i < n; i++) {
          double v = c1[i] / n1[i];
          if (isnan(v)) v = 0;
          if (sign > 0) { if (v > maxdrop) maxdrop = v; } else { if (v > maxflare) maxflare = v; }
        }
      }
    }
    if (bad) { n_invalid++; printf("fold %ld %.2f invalid\n", kic, dur); continue; }
    /* apply_deemphasis_weights, then NASA's fold_periods squares the normalization */
    for (long i = 0; i < 3 * n; i++) {
      double wv = wsr_d[i];
      cf[i] = (float)(ch[i] * wv);
      nf2[i] = wv == 0 ? 0.0f : (float)(nh[i] * nh[i]);
    }
    if (dumpdir) {
      mkdir(dumpdir, 0755);
      char p[1024];
      snprintf(p, sizeof p, "%s/d%02ld_corr.f32", dumpdir, k + 1); FILE *f = fopen(p, "wb"); fwrite(cf, 4, 3 * n, f); fclose(f);
      snprintf(p, sizeof p, "%s/d%02ld_norm.f32", dumpdir, k + 1); f = fopen(p, "wb"); fwrite(nf2, 4, 3 * n, f); fclose(f);
    }
    if (getenv("KR_NO_FOLD")) continue;
    int64_t badin = kf_check_inputs(cf, nf2, (int32_t)(3 * n));
    if (badin) { fprintf(stderr, "%ld %.2f: invalid fold input at %lld\n", kic, dur, (long long)badin - 1); status_ok = 0; continue; }
    double step; int32_t np;
    double *per = grid(dur, cph, sr, rho, (int32_t)n, (int32_t)(3 * n), &step, &np);
    kf_q *pq = (kf_q *)malloc((size_t)np * sizeof(kf_q));
    for (int32_t i = 0; i < np; i++) pq[i] = kf_to_q(per[i]);
    float *mx = (float *)malloc((size_t)np * 4), *mn = (float *)malloc((size_t)np * 4);
    float *me = (float *)malloc((size_t)np * 4), *vf = (float *)malloc((size_t)np * 4);
    kf_q *lx = (kf_q *)malloc((size_t)np * 8), *ln = (kf_q *)malloc((size_t)np * 8);
    double ms = 0, tf = now_s();
#ifdef FOLD_CPU
    int rc = kf_fold_periods(cf, nf2, (int32_t)(3 * n), pq, np, kf_to_q(step), minses, mx, lx, mn, ln, me, vf, NULL, NULL);
#else
    int rc = kfg_fold_periods(cf, nf2, (int32_t)(3 * n), pq, np, kf_to_q(step), minses, mx, lx, mn, ln, me, vf, NULL, NULL, &ms);
#endif
    fold_s += now_s() - tf;
    if (rc) { fprintf(stderr, "%ld %.2f: fold failed\n", kic, dur); return 1; }
    int32_t bi = 0, nab = 0; float minm = 0;
    for (int32_t i = 0; i < np; i++) {
      if (mx[i] > mx[bi]) bi = i;
      if (mx[i] >= thr) nab++;
      if (mn[i] < minm) minm = mn[i];
    }
    double pd = per[bi] / (sr * cpd), ep = t0 + (kf_from_q(lx[bi]) / sr) / cpd;
    printf("fold %ld %.2f %.4f %.8f %.6f %.4f %d %d %.4f %.1f\n", kic, dur, mx[bi], pd, ep, minm, np, nab, 0.0, ms);
    enum { K = 5 };
    int32_t pk[K]; int npk = 0;
    for (int r = 0; r < K; r++) {
      int32_t b = -1;
      for (int32_t i = 0; i < np; i++) {
        if (mx[i] <= 0 || (i > 0 && mx[i - 1] > mx[i]) || (i + 1 < np && mx[i + 1] > mx[i])) continue;
        int near = 0;
        for (int q = 0; q < npk && !near; q++) near = fabs(per[i] / per[pk[q]] - 1.0) < 0.005;
        if (!near && (b < 0 || mx[i] > mx[b])) b = i;
      }
      if (b < 0) break;
      pk[npk++] = b;
      printf("peak %ld %.2f %d %.4f %.8f %.6f\n", kic, dur, r + 1, mx[b], per[b] / (sr * cpd), t0 + (kf_from_q(lx[b]) / sr) / cpd);
    }
    if (mx[bi] > best_mes) { best_mes = mx[bi]; best_p = pd; best_e = ep; best_d = dur; }
    free(per); free(pq); free(mx); free(mn); free(me); free(vf); free(lx); free(ln);
  }
  const char *status = !status_ok ? "fold-input" : (maxdrop > dthr || maxflare > dthr) ? "dropout-check" : "ok";
  printf("best %ld %.2f %.4f %.8f %.6f\n", kic, best_d, best_mes, best_p, best_e);
  printf("star %ld %s whiten_s %.2f fold_s %.2f max_dropout_stat %.4g max_flare_stat %.4g invalid_durations %d\n", kic,
         status, now_s() - tw0 - fold_s, fold_s, maxdrop, maxflare, n_invalid);
  return 0;
}
