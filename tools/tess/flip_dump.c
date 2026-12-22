/* flip_dump DIR: turn a tess_dump.py dump into its flux-flipped control, in place. flux.f64 is negated and the
 * positive-outlier marks (posout.f64, outind.f64, outfill.f64) are recomputed with tess_dump.py's rule: per sector
 * label, flux > 5 x 1.4826 x MAD over the good cadences. Difference from TESS_INVERT=1: that flips before the
 * high-pass, whose clipping is slightly asymmetric (-2.5 / +4 sigma); this flips after it. Build: cc -O2 -lm */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
static double *rd(const char *d, const char *f, long *n) {
  char p[2000]; snprintf(p, sizeof p, "%s/%s", d, f); FILE *h = fopen(p, "rb");
  if (!h) { perror(p); exit(2); }
  fseek(h, 0, SEEK_END); *n = ftell(h) / 8; rewind(h);
  double *x = malloc(8 * (*n + 1)); if (!x || (long)fread(x, 8, *n, h) != *n) { fprintf(stderr, "read %s\n", p); exit(2); }
  fclose(h); return x;
}
static void wr(const char *d, const char *f, const double *x, long n) {
  char p[2000]; snprintf(p, sizeof p, "%s/%s", d, f); FILE *h = fopen(p, "wb");
  if (!h || (long)fwrite(x, 8, n, h) != n || fclose(h)) { perror(p); exit(2); }
}
static int cmp(const void *a, const void *b) { double x = *(const double *)a, y = *(const double *)b; return (x > y) - (x < y); }
static double med(double *x, long n) { qsort(x, n, 8, cmp); return n % 2 ? x[n / 2] : .5 * (x[n / 2 - 1] + x[n / 2]); }
int main(int c, char **v) {
  if (c != 2) { fprintf(stderr, "usage: flip_dump DIR\n"); return 2; }
  long n, m, nf; double *x = rd(v[1], "flux.f64", &n), *q = rd(v[1], "qlabel.f64", &m), *fi = rd(v[1], "fillidx.f64", &nf);
  if (m != n) { fprintf(stderr, "length mismatch\n"); return 2; }
  char *good = malloc(n); memset(good, 1, n);
  for (long i = 0; i < nf; i++) good[(long)fi[i] - 1] = 0;
  double *ind = calloc(n, 8), *t = malloc(8 * n), *po = malloc(8 * n), *z; long np = 0; double qmax = 0;
  for (long i = 0; i < n; i++) { x[i] = -x[i]; if (q[i] > qmax) qmax = q[i]; }
  for (long s = 1; s <= (long)qmax; s++) {
    long k = 0; for (long i = 0; i < n; i++) if (good[i] && q[i] == s) t[k++] = x[i];
    if (k < 5) continue;
    double md = med(t, k); for (long i = 0; i < k; i++) t[i] = fabs(t[i] - md);
    double sg = 1.4826 * med(t, k);
    for (long i = 0; i < n; i++) if (good[i] && q[i] == s && x[i] > 5 * sg) ind[i] = 1;
  }
  for (long i = 0; i < n; i++) if (ind[i]) po[np++] = i + 1;
  z = calloc(np + 1, 8);
  wr(v[1], "flux.f64", x, n); wr(v[1], "outind.f64", ind, n); wr(v[1], "posout.f64", po, np); wr(v[1], "outfill.f64", z, np);
  return 0;
}
