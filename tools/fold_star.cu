/* fold_star: GPU fold of one star's TPS folding inputs (written by tests/octave/pilot/prefold_dump.m)
 * over the DR25 period grid for every trial duration; prints, per duration, the strongest MES and
 * its period / epoch (NASA's first-pass fold, no vetoes), plus the number of trial periods whose
 * max MES reaches the 7.1 threshold.
 * Usage: fold_star <dump dir> [threshold]      Build with -DFOLD_CPU to use the CPU kfold instead.
 * Output lines:  fold <kic> <dur_h> <mes> <period_d> <epoch_mjd> <min_mes> <n_periods> <n_above> <rmscdpp> <gpu_ms>
 *               peak <kic> <dur_h> <rank> <mes> <period_d> <epoch_mjd>   (5 strongest local maxima)
 *               best <kic> <dur_h> <mes> <period_d> <epoch_mjd> */
#include "../src/kfold.h"
#ifndef FOLD_CPU
#include "../src/kfold_cuda.h"
#endif
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* compute_search_periods.m with DR25 parameters (as tools/bench_gpu.cu; validated in gate 3a) */
static double *grid(double dur_h, double cph, int32_t sr, double rho, int32_t n_lc, int32_t n_sr,
                    double *step, int32_t *np) {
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

static float *readf(const char *path, int32_t want) {
  FILE *f = fopen(path, "rb");
  if (!f) { perror(path); exit(2); }
  float *x = (float *)malloc((size_t)want * sizeof(float));
  if (fread(x, sizeof(float), want, f) != (size_t)want) { fprintf(stderr, "short read %s\n", path); exit(2); }
  fclose(f);
  return x;
}

int main(int argc, char **argv) {
  if (argc < 2) { fprintf(stderr, "usage: %s dumpdir [threshold]\n", argv[0]); return 2; }
  const char *dir = argv[1];
  double thr = argc > 2 ? atof(argv[2]) : 7.1;
  char path[1024], key[64], tag[16];
  snprintf(path, sizeof path, "%s/meta.txt", dir);
  FILE *m = fopen(path, "r");
  if (!m) { perror(path); return 2; }
  long kic = 0; int32_t ncad = 0, sr = 3, minses = 3; double cph = 0, cpd = 0, t0 = 0, rho = 0.95;
  int nd = 0; char tags[64][16]; double durs[64], cdpp[64];
  char line[512];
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
    else if (!strcmp(key, "dur") && nd < 64) {
      cdpp[nd] = NAN;
      if (sscanf(line, "%*s %15s %lf rmscdpp %lf", tag, &durs[nd], &cdpp[nd]) >= 2) {
        strcpy(tags[nd], tag); nd++;
      }
    }
  }
  fclose(m);
  if (!ncad || !cph || !nd) { fprintf(stderr, "%s: incomplete meta\n", dir); return 2; }
  int32_t n = ncad * sr;
  double best_mes = -1, best_p = 0, best_e = 0, best_d = 0;
  for (int k = 0; k < nd; k++) {
    snprintf(path, sizeof path, "%s/%s_corr.f32", dir, tags[k]);
    float *c = readf(path, n);
    snprintf(path, sizeof path, "%s/%s_norm.f32", dir, tags[k]);
    float *w = readf(path, n);
    int64_t bad = kf_check_inputs(c, w, n);
    if (bad) { fprintf(stderr, "%ld %s: invalid fold input at %lld\n", kic, tags[k], (long long)bad - 1); return 1; }
    double step; int32_t np;
    double *per = grid(durs[k], cph, sr, rho, ncad, n, &step, &np);
    kf_q *pq = (kf_q *)malloc((size_t)np * sizeof(kf_q));
    for (int32_t i = 0; i < np; i++) pq[i] = kf_to_q(per[i]);
    float *mx = (float *)malloc((size_t)np * 4), *mn = (float *)malloc((size_t)np * 4);
    float *me = (float *)malloc((size_t)np * 4), *vf = (float *)malloc((size_t)np * 4);
    kf_q *lx = (kf_q *)malloc((size_t)np * 8), *ln = (kf_q *)malloc((size_t)np * 8);
    double ms = 0;
#ifdef FOLD_CPU
    int rc = kf_fold_periods(c, w, n, pq, np, kf_to_q(step), minses, mx, lx, mn, ln, me, vf, NULL, NULL);
#else
    int rc = kfg_fold_periods(c, w, n, pq, np, kf_to_q(step), minses, mx, lx, mn, ln, me, vf, NULL, NULL, &ms);
#endif
    if (rc) { fprintf(stderr, "%ld %s: fold failed\n", kic, tags[k]); return 1; }
    int32_t bi = 0, nab = 0; float minm = 0;
    for (int32_t i = 0; i < np; i++) {
      if (mx[i] > mx[bi]) bi = i;
      if (mx[i] >= thr) nab++;
      if (mn[i] < minm) minm = mn[i];
    }
    double pd = per[bi] / (sr * cpd), ep = t0 + (kf_from_q(lx[bi]) / sr) / cpd;
    printf("fold %ld %.2f %.4f %.8f %.6f %.4f %d %d %.4f %.1f\n", kic, durs[k], mx[bi], pd, ep, minm, np, nab,
           cdpp[k], ms);
    /* strongest local maxima of MES(period), at least 0.5 % apart in period: lets later analysis see
       a known signal that is not the overall maximum (multi-planet systems, harmonics) */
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
      printf("peak %ld %.2f %d %.4f %.8f %.6f\n", kic, durs[k], r + 1, mx[b], per[b] / (sr * cpd),
             t0 + (kf_from_q(lx[b]) / sr) / cpd);
    }
    if (mx[bi] > best_mes) { best_mes = mx[bi]; best_p = pd; best_e = ep; best_d = durs[k]; }
    free(c); free(w); free(per); free(pq); free(mx); free(mn); free(me); free(vf); free(lx); free(ln);
  }
  printf("best %ld %.2f %.4f %.8f %.6f\n", kic, best_d, best_mes, best_p, best_e);
  return 0;
}
