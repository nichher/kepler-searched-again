/* whiten_units.c - compare pieces of the C whitening port with NASA's code on small inputs written
 * by tests/octave/whiten/whiten_units.m: moving_circular_mad (with NASA's median_filter mex),
 * fill_missing_quarters_via_reflection and set_trial_transit_pulse.
 * usage: whiten_units DIR    (exit 0 when all cases agree) */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "../src/whiten.h"

static double *rd(const char *dir, const char *name, long *n) {
  char p[4096];
  snprintf(p, sizeof p, "%s/%s", dir, name);
  FILE *f = fopen(p, "rb");
  if (!f) { *n = -1; return NULL; }
  fseek(f, 0, SEEK_END);
  *n = ftell(f) / 8;
  fseek(f, 0, SEEK_SET);
  double *x = malloc((size_t)(*n ? *n : 1) * 8);
  if (fread(x, 8, (size_t)*n, f) != (size_t)*n) *n = -1;
  fclose(f);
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
  int nmm = 0, nrf = 0, npu = 0, bad = 0;
  double emm = 0, erf = 0, epu = 0;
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
      double *o = malloc((size_t)n1 * 8);
      if (n1 != b || n2 != b || wh_moving_circular_mad(x, b, c, d, 1, o)) {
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
      if (n1 != b || n2 != b || wh_reflect_fill(x, c, b)) { printf("reflect case %d: C failed\n", a); bad++; }
      else {
        double e = 0, my = 0;
        for (long i = 0; i < n1; i++) { e = fmax(e, fabs(x[i] - y[i])); my = fmax(my, fabs(y[i])); }
        e /= my;
        if (e > 1e-15) { printf("reflect case %d (F %d len %d): max |d|/max %.3e\n", a, b, c, e); bad++; }
        if (e > erf) erf = e;
        nrf++;
      }
      free(x); free(y);
    } else if (!strcmp(kind, "pulse") && nf == 4) {     /* width rows cols */
      char nx[64];
      long n1;
      snprintf(nx, sizeof nx, "pu%03d.f64", a);
      double *P = rd(dir, nx, &n1);
      double *q = malloc((size_t)3 * (a + 1) * 8);
      int plen[3];
      if (n1 != (long)b * c || b != a + 1 || c != 3 || wh_trial_pulses(a, q, plen)) {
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
  printf("%s\n", bad ? "FAILED" : "ALL OK");
  return bad ? 1 : 0;
}
