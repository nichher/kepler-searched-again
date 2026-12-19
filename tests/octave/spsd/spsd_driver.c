/* Test driver for src/spsd.h (tests/octave/spsd/spsd_units.m): one subfunction on inputs in DIR.
 *   spsd_driver contaminated DIR   det.u8 flux.f64 p.txt(medw standoff)   -> out.u8
 *   spsd_driver remove DIR         cad.u8 flux.f64 stat.f64               -> out.u8
 *   spsd_driver veto DIR           det.u8 tdet.u8 p.txt(prox)             -> out.u8
 *   spsd_driver peak DIR           stat.f64                               -> prints the 1-based index
 *   spsd_driver full DIR           drop/flare/trans.f64 (n x K) dflux.f64 params.txt -> out.u8 */
#include "../../../src/spsd.h"
#include <stdio.h>
static void *rd(const char *d, const char *nm, long *nbytes) {
  char p[1024]; snprintf(p, sizeof p, "%s/%s", d, nm);
  FILE *f = fopen(p, "rb"); if (!f) { perror(p); exit(2); }
  fseek(f, 0, SEEK_END); long b = ftell(f); fseek(f, 0, SEEK_SET);
  void *x = malloc(b ? b : 1); if (fread(x, 1, b, f) != (size_t)b) exit(2); fclose(f); *nbytes = b; return x;
}
static void wr(const char *d, const unsigned char *x, long n) {
  char p[1024]; snprintf(p, sizeof p, "%s/out.u8", d); FILE *f = fopen(p, "wb"); fwrite(x, 1, n, f); fclose(f);
}
int main(int argc, char **argv) {
  if (argc < 3) return 2;
  const char *m = argv[1], *d = argv[2]; long b;
  char pp[1024]; snprintf(pp, sizeof pp, "%s/p.txt", d);
  if (!strcmp(m, "contaminated")) {
    unsigned char *det = (unsigned char *)rd(d, "det.u8", &b); long n = b;
    double *flux = (double *)rd(d, "flux.f64", &b); long w, so; FILE *f = fopen(pp, "r"); if (fscanf(f, "%ld %ld", &w, &so) != 2) return 2; fclose(f);
    unsigned char *o = (unsigned char *)malloc(n); if (spsd_contaminated(det, flux, n, w, so, o)) return 3; wr(d, o, n);
  } else if (!strcmp(m, "remove")) {
    unsigned char *cad = (unsigned char *)rd(d, "cad.u8", &b); long n = b;
    double *flux = (double *)rd(d, "flux.f64", &b), *st = (double *)rd(d, "stat.f64", &b);
    if (spsd_remove_false(cad, flux, n, st)) return 3; wr(d, cad, n);
  } else if (!strcmp(m, "veto")) {
    unsigned char *det = (unsigned char *)rd(d, "det.u8", &b); long n = b;
    unsigned char *td = (unsigned char *)rd(d, "tdet.u8", &b); long prox; FILE *f = fopen(pp, "r"); if (fscanf(f, "%ld", &prox) != 1) return 2; fclose(f);
    spsd_veto(det, td, n, prox); wr(d, det, n);
  } else if (!strcmp(m, "peak")) {
    double *st = (double *)rd(d, "stat.f64", &b); printf("%ld\n", spsd_peak_center(st, b / 8) + 1);
  } else if (!strcmp(m, "full")) {
    double *fl = (double *)rd(d, "dflux.f64", &b); long n = b / 8;
    double *D = (double *)rd(d, "drop.f64", &b), *F = (double *)rd(d, "flare.f64", &b), *T = (double *)rd(d, "trans.f64", &b);
    long K = b / 8 / n; double dthr, tthr, cpd, mf, so, cp; long kk;
    snprintf(pp, sizeof pp, "%s/params.txt", d); FILE *f = fopen(pp, "r");
    if (fscanf(f, "%lf %lf %lf %lf %lf %lf %ld", &dthr, &tthr, &cpd, &mf, &so, &cp, &kk) != 7) return 2; fclose(f);
    spsd_acc a; spsd_acc_init(&a, n, dthr, tthr);
    for (long k = 0; k < K; k++) spsd_acc_add(&a, D + k * n, F + k * n, T + k * n);
    unsigned char *o = (unsigned char *)malloc(n);
    if (spsd_cadences(&a, fl, cpd, mf, so, (long)cp, o) < 0) return 3; wr(d, o, n);
  } else return 2;
  return 0;
}
