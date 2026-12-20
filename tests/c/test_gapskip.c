/* CPU check of src/kfold_gapskip.h: the screening fold's phase loop with and without gap skipping must
 * give the same accumulators bit for bit (sums, absolute sums, valid counts, per accumulator), for unit
 * and fractional phase steps, runs at the start, middle and end of the data, and -0.0 samples.
 * The loops below mirror screen_kernel in src/kfold_cuda_screen.cu (generic path). No GPU needed. */
#include "../../src/kfold_gapskip.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define SHIFT KGS_SHIFT
#define HALF ((int64_t)1 << (SHIFT - 1))
typedef struct { float n, d, a; int count; } acc;
static void add(acc *A, float x, float y) { A->n += x; A->d += y; A->a += fabsf(x); A->count += (y > 0.0f); }
static uint64_t st = 0x9E3779B97F4A7C15ull;
static double urand(void) { st ^= st << 13; st ^= st >> 7; st ^= st << 17; return (double)(st >> 11) / 9007199254740992.0; }

static void plain(const float *x, const float *y, int64_t q0, int64_t P, int64_t limit, acc *a0, acc *a1) {
  int64_t q = q0;
  while (q <= limit - P) {
    int k0 = (int)(q >> SHIFT); q += P; int k1 = (int)(q >> SHIFT); q += P;
    add(a0, x[k0], y[k0]); add(a1, x[k1], y[k1]);
  }
  if (q <= limit) { int k = (int)(q >> SHIFT); add(a0, x[k], y[k]); }
}
static long reads_skip, reads_plain;
static void skipping(const float *x, const float *y, int64_t q0, int64_t P, int64_t limit, int nclosed,
                     const int32_t *kb, const int32_t *ke, int32_t open, acc *a0, acc *a1) {
  for (int r = 0; r < nclosed; ++r) {
    int j = kb[r]; const int je = ke[r]; int64_t qs = q0 + (int64_t)j * P;
    if ((j & 1) && j < je) { int k = (int)(qs >> SHIFT); add(a1, x[k], y[k]); qs += P; ++j; reads_skip++; }
    for (; j + 2 <= je; j += 2) {
      int k0 = (int)(qs >> SHIFT); qs += P; int k1 = (int)(qs >> SHIFT); qs += P;
      add(a0, x[k0], y[k0]); add(a1, x[k1], y[k1]); reads_skip += 2;
    }
    if (j < je) { int k = (int)(qs >> SHIFT); add(a0, x[k], y[k]); reads_skip++; }
  }
  int64_t q = limit + 1;
  if (open != INT32_MAX) {
    q = q0 + (int64_t)open * P;
    if ((open & 1) && q <= limit) { int k = (int)(q >> SHIFT); add(a1, x[k], y[k]); q += P; reads_skip++; }
  }
  while (q <= limit - P) {
    int k0 = (int)(q >> SHIFT); q += P; int k1 = (int)(q >> SHIFT); q += P;
    add(a0, x[k0], y[k0]); add(a1, x[k1], y[k1]); reads_skip += 2;
  }
  if (q <= limit) { int k = (int)(q >> SHIFT); add(a0, x[k], y[k]); reads_skip++; }
}

int main(void) {
  long bad = 0, cases = 0, skipped_ranges = 0;
  for (int trial = 0; trial < 60; ++trial) {
    int n = 3000 + (int)(urand() * 40000);
    float *x = malloc(n * sizeof *x), *y = malloc(n * sizeof *y);
    unsigned char *z = malloc(n);
    for (int i = 0; i < n; ++i) { x[i] = (float)(urand() * 2 - 1); y[i] = (float)(urand() + 0.01); }
    int nr = (int)(urand() * 12);
    for (int r = 0; r < nr; ++r) {                 /* zero runs, some touching the ends, some short */
      int len = urand() < 0.3 ? (int)(urand() * 400) : 500 + (int)(urand() * n / 3);
      int s = (int)(urand() * n); if (urand() < 0.15) s = 0; if (urand() < 0.15) s = n - len;
      if (s < 0) s = 0;
      for (int i = s; i < s + len && i < n; ++i) { x[i] = urand() < 0.5 ? 0.0f : -0.0f; y[i] = 0.0f; }
    }
    for (int i = 0; i < n; ++i) z[i] = (x[i] == 0.0f && y[i] == 0.0f);
    kgs_runs runs; kgs_find_runs(z, n, &runs);
    for (int r = 0; r < runs.count; ++r) {         /* runs: inside the data, all zero, ascending, disjoint */
      if (runs.start[r] < 0 || runs.end[r] > n || runs.end[r] - runs.start[r] < KGS_MIN_RUN) bad++;
      if (r && runs.start[r] < runs.end[r - 1]) bad++;
      for (int i = runs.start[r]; i < runs.end[r]; ++i) if (!z[i]) { bad++; break; }
    }
    int64_t last = (int64_t)(n - 1) << SHIFT, limit = last + HALF;
    for (int pi = 0; pi < 300; ++pi) {
      double Pd = pi < 20 ? 3.0 + urand() * 30 : (pi < 200 ? 30 + urand() * 600 : 600 + urand() * (n / 3.0));
      int64_t P = (int64_t)llround(Pd * (double)((int64_t)1 << SHIFT));
      double sd = (pi % 3 == 0) ? 1.0 : 0.05 + urand() * 0.95;
      int64_t step = (pi % 3 == 0) ? ((int64_t)1 << SHIFT) : (int64_t)llround(sd * (double)((int64_t)1 << SHIFT));
      int64_t nph = (P + step - 1) / step;
      int end = (int)nph; if (urand() < 0.2) end = 1 + (int)(urand() * (double)(nph - 1));   /* partial plans (active < nph) */
      int32_t kb[KGS_MAX_RUNS], ke[KGS_MAX_RUNS], open;
      int nc = kgs_segments(&runs, P, (int64_t)(end - 1) * step + HALF, kb, ke, &open);
      skipped_ranges += nc;
      int stride = end > 400 ? end / 200 : 1;
      for (int i = 0; i < end; i += stride) {
        int64_t q0 = (int64_t)i * step + HALF;
        acc p0 = {0, 0, 0, 0}, p1 = {0, 0, 0, 0}, s0 = {0, 0, 0, 0}, s1 = {0, 0, 0, 0};
        plain(x, y, q0, P, limit, &p0, &p1);
        reads_plain += (limit - q0) / P + 1;
        skipping(x, y, q0, P, limit, nc, kb, ke, open, &s0, &s1);
        cases++;
        if (memcmp(&p0, &s0, sizeof p0) || memcmp(&p1, &s1, sizeof p1)) {
          if (bad < 5) fprintf(stderr, "mismatch trial %d P %.3f step %.3f phase %d\n", trial, Pd, sd, i);
          bad++;
        }
      }
      { int i = end - 1; int64_t q0 = (int64_t)i * step + HALF;        /* the last phase always */
        acc p0 = {0, 0, 0, 0}, p1 = {0, 0, 0, 0}, s0 = {0, 0, 0, 0}, s1 = {0, 0, 0, 0};
        plain(x, y, q0, P, limit, &p0, &p1); skipping(x, y, q0, P, limit, nc, kb, ke, open, &s0, &s1); cases++;
        reads_plain += (limit - q0) / P + 1;
        if (memcmp(&p0, &s0, sizeof p0) || memcmp(&p1, &s1, sizeof p1)) bad++; }
    }
    free(x); free(y); free(z);
  }
  printf("GAPSKIP: %ld phase folds, %ld mismatches, %ld skip ranges used, reads %.1f%% of the plain loop\n",
         cases, bad, skipped_ranges, 100.0 * reads_skip / (double)reads_plain);
  return bad != 0 || skipped_ranges == 0;
}
