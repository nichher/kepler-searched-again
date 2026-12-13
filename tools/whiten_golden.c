/* whiten_golden.c - compare the C whitening port (src/whiten.c) with golden dumps of NASA's TPS
 * (compute_cdpp_time_series run under Octave, tests/octave/gate3b/dump_cdpp.m).
 *
 * usage: whiten_golden DIR [CADENCES_PER_HOUR]
 * DIR holds raw little-endian float64 files: in_qlabel, in_outind, in_outfill, flux_stitched,
 * flux_final, whitened_flux, pos_outliers, and per trial duration dNN_{extflux,wcoef,corrhr,normhr}
 * plus manifest.txt. Exit status 0 when every comparison is within tolerance.
 */
#define _POSIX_C_SOURCE 199309L
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "../src/whiten.h"

static double *read_f64(const char *dir, const char *name, long *n) {
  char path[4096];
  snprintf(path, sizeof path, "%s/%s", dir, name);
  FILE *f = fopen(path, "rb");
  if (!f) { *n = -1; return NULL; }
  fseek(f, 0, SEEK_END);
  long bytes = ftell(f);
  fseek(f, 0, SEEK_SET);
  *n = bytes / 8;
  double *x = malloc((size_t)(*n ? *n : 1) * sizeof(double));
  if (!x || fread(x, 8, (size_t)*n, f) != (size_t)*n) { fclose(f); free(x); *n = -1; return NULL; }
  fclose(f);
  return x;
}

static double now(void) {
  struct timespec ts;
  clock_gettime(CLOCK_MONOTONIC, &ts);
  return ts.tv_sec + 1e-9 * ts.tv_nsec;
}

/* max |a-b| / max |b|; worst element index in *iw */
static double nerr(const double *a, const double *b, long n, long *iw) {
  double mb = 0, md = 0;
  long w = 0;
  for (long i = 0; i < n; i++) {
    if (fabs(b[i]) > mb) mb = fabs(b[i]);
    double d = fabs(a[i] - b[i]);
    if (!(d <= md)) { md = d; w = i; }
  }
  if (iw) *iw = w;
  return mb > 0 ? md / mb : md;
}


static int cmpd(const void *a, const void *b) {
  double x = *(const double *)a, y = *(const double *)b;
  return (x > y) - (x < y);
}
/* median, 99.9th percentile and max of v[0..n) (sorts v) */
static void dist(double *v, long n, double *med, double *p999, double *mx) {
  if (n <= 0) { *med = *p999 = *mx = 0; return; }
  qsort(v, (size_t)n, sizeof(double), cmpd);
  *med = v[n / 2]; *p999 = v[(long)(0.999 * (n - 1))]; *mx = v[n - 1];
}

static int fails = 0;
static void check(const char *what, double err, double tol) {
  int ok = err <= tol;
  if (!ok) fails++;
  printf("  %-34s %10.3e  (tol %.0e) %s\n", what, err, tol, ok ? "ok" : "FAIL");
}

int main(int argc, char **argv) {
  if (argc < 2) { fprintf(stderr, "usage: %s DIR [cadencesPerHour]\n", argv[0]); return 2; }
  const char *dir = argv[1];
  int odd_fix = getenv("WH_ODD_FIX") != NULL;
  if (odd_fix) wh_set_median_odd_fix(1);   /* measure NASA bug 8's effect (checks then fail) */
  double cph = argc > 2 ? atof(argv[2]) : 2.0391251008976989;
  long n, nl, no, nf;
  double *qlab = read_f64(dir, "in_qlabel.f64", &nl);
  double *oind = read_f64(dir, "in_outind.f64", &no);
  double *ofill = read_f64(dir, "in_outfill.f64", &nf);
  double *flux0 = read_f64(dir, "flux_stitched.f64", &n);
  long n1, nw, np;
  double *flux1 = read_f64(dir, "flux_final.f64", &n1);
  double *wfl = read_f64(dir, "whitened_flux.f64", &nw);
  double *posg = read_f64(dir, "pos_outliers.f64", &np);
  if (!qlab || !oind || !flux0 || !flux1 || !wfl || nl != n || no != n || n1 != n || nw != n) {
    fprintf(stderr, "missing or inconsistent input files in %s\n", dir);
    return 2;
  }
  int *lab = malloc(n * sizeof(int));
  unsigned char *out = malloc(n);
  for (long i = 0; i < n; i++) { lab[i] = (int)qlab[i]; out[i] = oind[i] != 0; }

  char mpath[4096];
  snprintf(mpath, sizeof mpath, "%s/manifest.txt", dir);
  FILE *mf = fopen(mpath, "r");
  if (!mf) { fprintf(stderr, "no manifest\n"); return 2; }
  char line[1024];
  wh_ctx *ctx = NULL;
  wh_star st0, st;
  int have = 0;
  double t_init = 0, t_w = 0, t_s = 0;
  double worst_ses = 0;
  int ndur = 0;
  while (fgets(line, sizeof line, mf)) {
    char tag[16];
    double dur, vwin;
    int F, nq, nb, ncad, nout, nfill;
    if (line[0] == '\n' || line[0] == '#') continue;
    if (sscanf(line, "%15s dur_h %lf L %d nQ %d nB %d nCad %d vwin %lf nOut %d nFill %d", tag, &dur, &F,
               &nq, &nb, &ncad, &vwin, &nout, &nfill) != 9) {
      printf("malformed manifest line: %s", line);
      fails++;
      continue;
    }
    ndur++;
    if (ncad != n) { printf("  %s: manifest says %d cadences, inputs have %ld\n", tag, ncad, n); fails++; continue; }
    int width = wh_pulse_width(cph, dur), vw = wh_variance_window(width, 7.0);
    printf("%s  %5.2f h  width %2d  vwin %3d (NASA %g)\n", tag, dur, width, vw, vwin);
    if (vw != (int)vwin) { printf("  variance window mismatch\n"); fails++; continue; }
    if (!have) {
      ctx = wh_ctx_new(F, wh_daub12, WH_FILTER_LEN);
      double t0 = now();
      if (!ctx || wh_star_init(&st, ctx, flux1, lab, (int)n, out, ofill, (int)nf) ||
          wh_star_init(&st0, ctx, flux0, lab, (int)n, out, ofill, (int)nf)) {
        fprintf(stderr, "init failed\n");
        return 2;
      }
      t_init = now() - t0;
      if (wh_ctx_nbands(ctx) != nb || st.lay.nq != nq) { printf("  layout mismatch\n"); return 1; }
      have = 1;
    }
    char nm[64];
    long ne, nwc, nc, nn;
    snprintf(nm, sizeof nm, "%s_extflux.f64", tag);
    double *ext = read_f64(dir, nm, &ne);
    snprintf(nm, sizeof nm, "%s_wcoef.f64", tag);
    double *wcg = read_f64(dir, nm, &nwc);
    snprintf(nm, sizeof nm, "%s_corrhr.f64", tag);
    double *chg = read_f64(dir, nm, &nc);
    snprintf(nm, sizeof nm, "%s_normhr.f64", tag);
    double *nhg = read_f64(dir, nm, &nn);
    if (ne != (long)F * nq || nwc != (long)F * nb * nq || nc != 3 * n || nn != 3 * n) {
      printf("  golden size mismatch\n");
      fails++;
      continue;
    }
    long iw;
    check("extended flux (max|d|/max)", nerr(st.ext, ext, ne, &iw), 1e-13);
    double *w = malloc(nwc * sizeof(double));
    double t0 = now();
    if (wh_whitening_coefficients(&st, vw, w)) { printf("  whitening failed\n"); fails++; continue; }
    t_w += now() - t0;
    /* per-column relative error of the whitening coefficients */
    double werr = 0;
    for (long i = 0; i < nwc; i++) {
      double e = (w[i] == wcg[i]) ? 0.0 : fabs(w[i] - wcg[i]) / fabs(wcg[i]);
      if (!(e <= werr)) { werr = e; iw = i; }
    }
    check("whitening coeffs (max rel)", werr, 1e-12);
    if (werr > 1e-12) {
      long q = iw / ((long)F * nb), b = (iw / F) % nb, k = iw % F;
      printf("    worst at quarter %ld band %ld k %ld: C %.17g NASA %.17g\n", q, b + 1, k, w[iw], wcg[iw]);
    }
    double *ch = malloc(3 * n * sizeof(double)), *nh = malloc(3 * n * sizeof(double));
    t0 = now();
    int hr = wh_hires(&st, w, width, ch, nh);
    if (hr < 0) { printf("  statistics failed\n"); fails++; free(ext); free(wcg); free(chg); free(nhg); free(w); free(ch); free(nh); continue; }
    if (hr > 0) printf("  note: non-finite statistics (NASA marks such a duration invalid)\n");
    t_s += now() - t0;
    check("corr hi-res (max|d|/max)", nerr(ch, chg, 3 * n, &iw), 1e-11);
    check("norm hi-res (max|d|/max)", nerr(nh, nhg, 3 * n, &iw), 1e-11);
    double se = 0;
    for (long i = 0; i < 3 * n; i++) {
      if (nhg[i] == 0 && nh[i] == 0) continue;
      double a = ch[i] / nh[i], b = chg[i] / nhg[i], d = fabs(a - b);
      if (!(d <= se)) se = d;
    }
    if (se > worst_ses) worst_ses = se;
    check("SES max |d| (sigma)", se, 1e-9);
    if (odd_fix) {   /* bug-8 effect: distributions over in-quarter samples */
      double *rn = malloc(3 * n * sizeof(double)), *rs = malloc(3 * n * sizeof(double)), m1, p1, x1, m2, p2, x2;
      double *a = malloc(3 * n * sizeof(double)), *bq = malloc(3 * n * sizeof(double));
      long k = 0;
      for (long i = 0; i < 3 * n; i++) if (nhg[i] > 0 && nh[i] > 0) {
        rn[k] = fabs(nh[i] - nhg[i]) / nhg[i]; rs[k] = fabs(ch[i] / nh[i] - chg[i] / nhg[i]);
        a[k] = nh[i]; bq[k] = nhg[i]; k++;
      }
      dist(rn, k, &m1, &p1, &x1); dist(rs, k, &m2, &p2, &x2);
      double ma, mb, d1, d2;
      dist(a, k, &ma, &d1, &d2); dist(bq, k, &mb, &d1, &d2);
      printf("    bug 8: |dnorm|/norm median %.2e p99.9 %.2e max %.2e; |dSES| median %.2e p99.9 %.2e max %.2e;"
             " median CDPP change %+.3f%%\n", m1, p1, x1, m2, p2, x2, 100 * (mb / ma - 1));
      free(rn); free(rs); free(a); free(bq);
    }
    if (!strcmp(tag, "d01")) {
      /* whitened flux of the final (post-haircut) flux, and the haircut's outlier search on the
       * stitched flux */
      double *wf = malloc(n * sizeof(double));
      double *w0 = malloc(nwc * sizeof(double)), *wf0 = malloc(n * sizeof(double));
      int *pos = malloc(n * sizeof(int));
      if (!wf || !w0 || !wf0 || !pos || wh_whitened_flux(&st, w, wf) ||
          wh_whitening_coefficients(&st0, vw, w0) || wh_whitened_flux(&st0, w0, wf0)) {
        printf("  whitened flux / haircut inputs failed\n");
        fails++;
        free(wf); free(w0); free(wf0); free(pos);
        free(ext); free(wcg); free(chg); free(nhg); free(w); free(ch); free(nh);
        continue;
      }
      check("whitened flux (max|d|/max)", nerr(wf, wfl, n, &iw), 1e-11);
      int npos = wh_positive_outliers(wf0, flux0, (int)n, 12.0, pos);
      if (npos < 0) { printf("  positive-outlier search failed\n"); fails++; npos = 0; }
      int same = npos == np;
      for (int i = 0; same && i < npos; i++) same = pos[i] + 1 == (int)posg[i];
      printf("  positive outliers on the stitched flux: C %d, NASA %ld  %s\n", npos, np, same ? "ok" : "FAIL");
      if (!same) fails++;
      int npos1 = wh_positive_outliers(wf, flux1, (int)n, 12.0, pos), fresh = 0;
      if (npos1 < 0) { printf("  positive-outlier search failed\n"); fails++; npos1 = 0; }
      for (int i = 0; i < npos1; i++) {
        int seen = 0;
        for (long k = 0; k < np && !seen; k++) seen = pos[i] + 1 == (int)posg[k];
        fresh += !seen;
      }
      printf("  new positive outliers after the haircut: %d (NASA: loop ended, so 0)  %s\n", fresh,
             fresh ? "FAIL" : "ok");
      if (fresh) fails++;
      free(wf); free(w0); free(wf0); free(pos);
    }
    free(ext); free(wcg); free(chg); free(nhg); free(w); free(ch); free(nh);
  }
  fclose(mf);
  if (ndur == 0) { printf("no trial durations in the manifest\n"); fails++; }
  printf("%d trial durations compared\n", ndur);
  printf("timing: star init %.3f s (x2 stars), whitening %.3f s, statistics %.3f s (all durations)\n",
         t_init, t_w, t_s);
  printf("worst SES difference %.3e sigma\n%s\n", worst_ses, fails ? "FAILED" : "ALL OK");
  if (have) { wh_star_free(&st); wh_star_free(&st0); }
  wh_ctx_free(ctx);
  return fails ? 1 : 0;
}
