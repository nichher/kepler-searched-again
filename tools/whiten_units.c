/* whiten_units.c - compare pieces of the C whitening port with NASA's code on small inputs written
 * by tests/octave/whiten/whiten_units.m: moving_circular_mad (with NASA's median_filter mex),
 * fill_missing_quarters_via_reflection and set_trial_transit_pulse.
 * usage: whiten_units DIR    (exit 0 when all cases agree) */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "../src/whiten.h"

/* raw little-endian float64 file -> array; *n = sample count, or -1 (and NULL) on any problem */
static double *rd(const char *dir, const char *name, long *n) {
  char p[4096];
  *n = -1;
  snprintf(p, sizeof p, "%s/%s", dir, name);
  FILE *f = fopen(p, "rb");
  if (!f) return NULL;
  long bytes = (fseek(f, 0, SEEK_END) == 0) ? ftell(f) : -1;
  if (bytes < 0 || bytes % 8 || fseek(f, 0, SEEK_SET) != 0) { fclose(f); return NULL; }
  double *x = malloc((size_t)(bytes ? bytes : 8));
  if (!x || fread(x, 8, (size_t)(bytes / 8), f) != (size_t)(bytes / 8)) { fclose(f); free(x); return NULL; }
  fclose(f);
  *n = bytes / 8;
  return x;
}

int main(int argc, char **argv) {
  if (argc < 2) { fprintf(stderr, "usage: %s DIR\n", argv[0]); return 2; }
  const char *dir = argv[1];
  if (getenv("WH_ODD_FIX")) wh_set_median_odd_fix(1);   /* sensitivity check: must then fail */
  char p[4096], line[256];
  snprintf(p, sizeof p, "%s/manifest.txt", dir);
  FILE *m = fopen(p, "r");
  if (!m) { fprintf(stderr, "no manifest in %s\n", dir); return 2; }
  int nmm = 0, nrf = 0, npu = 0, now_ = 0, bad = 0;
  double emm = 0, erf = 0, epu = 0, eow = 0;
  while (fgets(line, sizeof line, m)) {
    char kind[16];
    int a, b, c, d;
    int nf = sscanf(line, "%15s %d %d %d %d", kind, &a, &b, &c, &d);
    if (!strcmp(kind, "movmad") && nf == 5) {          /* k n W sub */
      char nx[64], ny[64];
      long n1, n2;
      snprintf(nx, sizeof nx, "mm%03d_x.f64", a);
      snprintf(ny, sizeof ny, "mm%03d_y.f64", a);
      double *x = rd(dir, nx, &n1), *y = rd(dir, ny, &n2);
      double *o = (n1 == b && b > 0) ? malloc((size_t)b * 8) : NULL;
      if (!x || !y || !o || n1 != b || n2 != b || wh_moving_circular_mad(x, b, c, d, 1, o)) {
        printf("movmad case %d (n %d W %d sub %d): C failed\n", a, b, c, d);
        bad++;
      } else {
        double e = 0;
        for (long i = 0; i < n1; i++) {
          double r = (o[i] == y[i]) ? 0.0 : fabs(o[i] - y[i]) / fabs(y[i]);   /* y == 0: inf */
          if (!(r <= e)) e = r;
        }
        if (!(e == 0)) { printf("movmad case %d (n %d W %d sub %d): max rel diff %.3e\n", a, b, c, d, e); bad++; }
        if (e > emm) emm = e;
        nmm++;
      }
      free(x); free(y); free(o);
    } else if (!strcmp(kind, "reflect") && nf == 4) {   /* k F len */
      char nx[64], ny[64];
      long n1, n2;
      snprintf(nx, sizeof nx, "rf%03d_x.f64", a);
      snprintf(ny, sizeof ny, "rf%03d_y.f64", a);
      double *x = rd(dir, nx, &n1), *y = rd(dir, ny, &n2);
      if (!x || !y || n1 != b || n2 != b || wh_reflect_fill(x, c, b)) { printf("reflect case %d: C failed\n", a); bad++; }
      else {
        double e = 0, my = 0;
        for (long i = 0; i < n1; i++) { e = fmax(e, fabs(x[i] - y[i])); my = fmax(my, fabs(y[i])); }
        e /= my;
        if (e > 1e-15) { printf("reflect case %d (F %d len %d): max |d|/max %.3e\n", a, b, c, e); bad++; }
        if (e > erf) erf = e;
        nrf++;
      }
      free(x); free(y);
    } else if (!strcmp(kind, "owt") && nf == 4) {       /* k F nBands */
      char nx[64], ny[64];
      long n1, n2;
      snprintf(nx, sizeof nx, "ow%03d_x.f64", a);
      snprintf(ny, sizeof ny, "ow%03d_y.f64", a);
      double *x = rd(dir, nx, &n1), *y = rd(dir, ny, &n2);
      wh_ctx *ctx = wh_ctx_new(b, wh_daub12, WH_FILTER_LEN);
      double *o = (n2 > 0) ? malloc((size_t)n2 * 8) : NULL;
      if (!x || !y || !ctx || !o || n1 != b || n2 != (long)b * c || wh_ctx_nbands(ctx) != c || wh_owt(ctx, x, o)) {
        printf("owt case %d (F %d): C failed or shape mismatch\n", a, b);
        bad++;
      } else {
        double e = 0, my = 0;
        for (long i = 0; i < n2; i++) { e = fmax(e, fabs(o[i] - y[i])); my = fmax(my, fabs(y[i])); }
        e /= my;
        if (e > 1e-13) { printf("owt case %d (F %d): max |d|/max %.3e\n", a, b, e); bad++; }
        if (e > eow) eow = e;
        now_++;
      }
      free(x); free(y); free(o); wh_ctx_free(ctx);
    } else if (!strcmp(kind, "pulse") && nf == 4) {     /* width rows cols */
      char nx[64];
      long n1;
      snprintf(nx, sizeof nx, "pu%03d.f64", a);
      double *P = rd(dir, nx, &n1);
      double *q = (a > 0) ? malloc((size_t)3 * (a + 1) * 8) : NULL;
      int plen[3];
      if (!P || !q || n1 != (long)b * c || b != a + 1 || c != 3 || wh_trial_pulses(a, q, plen)) {
        printf("pulse %d: C failed or shape mismatch\n", a);
        bad++;
      } else {
        double e = 0;   /* NASA's column j is our pulse j; column 1 has a trailing 0 */
        for (int j = 0; j < 3; j++)
          for (int k = 0; k <= a; k++) {
            double ours = (k < plen[j]) ? q[j * (a + 1) + k] : 0.0;
            e = fmax(e, fabs(ours - P[j * b + k]));
          }
        if (e > 1e-13) { printf("pulse %d: max |d| %.3e\n", a, e); bad++; }
        if (e > epu) epu = e;
        npu++;
      }
      free(P); free(q);
    }
  }
  fclose(m);
  printf("moving_circular_mad: %d cases, max rel diff %.3e\n", nmm, emm);
  printf("reflection fill:     %d cases, max |d|/max %.3e\n", nrf, erf);
  printf("trial pulses:        %d widths, max |d| %.3e\n", npu, epu);
  printf("wavelet transform:   %d lengths, max |d|/max %.3e\n", now_, eow);
  if (nmm < 70 || nrf < 50 || npu < 40 || now_ < 4) {   /* a truncated manifest must not pass */
    printf("too few cases (expected >= 70 / 50 / 40 / 4)\n");
    bad++;
  }
  printf("%s\n", bad ? "FAILED" : "ALL OK");
  return bad ? 1 : 0;
}
