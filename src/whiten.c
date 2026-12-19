/* whiten.c - C port of NASA Kepler TPS whitening and single-event statistics. See whiten.h. */
#include <complex.h>
#include <fftw3.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "whiten.h"

/* daubechies_low_pass_scaling_filter(12) = daubcqf(12, 'min')', printed with %.17g from NASA's
 * daubcqf.m under Octave (round-trips exactly). */
const double wh_daub12[WH_FILTER_LEN] = {
  0.11154074335010924, 0.49462389039845295, 0.75113390802109792, 0.31525035170920362,
  -0.22626469396543669, -0.12976686756726558, 0.097501605587318033, 0.027522865530303767,
  -0.031582039317486155, 0.00055384220116135811, 0.0047772575109454535, -0.0010773010853084644,
};

/* tps/search/mfiles/load_master_pulse_polyfit.m */
const double wh_master_pulse[WH_POLYFIT_LEN] = {
  -0.037005450437059301, -0.39815015057894898, -0.55942417527073396, -0.60815128637891003,
  -0.64387307846652198, -0.67310101117934795, -0.69819125411528604, -0.72032557747821402,
  -0.74019833811978297, -0.75825905107666502, -0.77481971114457104, -0.79010727279973603,
  -0.80429316744824397, -0.81751135907541606, -0.829868603695743, -0.84145167561371903,
  -0.85233275096748695, -0.86257228946454301, -0.87222154739013402, -0.88132486525320797,
  -0.88992037241675204, -0.89804150454754395, -0.90571778061201802, -0.91297510324452102,
  -0.91983662376296005, -0.92632312480782297, -0.93245306872978995, -0.93824322804657301,
  -0.94370861380841597, -0.94886297500929995, -0.95371870736762998, -0.95828701195954202,
  -0.96257821412379896, -0.96660165108896201, -0.97036577710274996, -0.97387840422868199,
  -0.977146590717762, -0.98017672850110105, -0.98297466788210597, -0.98554569400976999,
  -0.98789457971210004, -0.99002561703953396, -0.99194264470264704, -0.99364907186263796,
  -0.99514789868611597, -0.996441733976559, -0.99753281018159801, -0.998422995977858,
  -0.99911380664087501, -0.99960641425903995, -0.99990164443131302, -1,
  -0.99990164443131302, -0.99960641425903995, -0.99911380664087501, -0.998422995977858,
  -0.99753281018159801, -0.996441733976559, -0.99514789868611597, -0.99364907186263796,
  -0.99194264470264704, -0.99002561703953396, -0.98789457971210004, -0.98554569400976999,
  -0.98297466788210597, -0.98017672850110105, -0.977146590717762, -0.97387840422868199,
  -0.97036577710274996, -0.96660165108896201, -0.96257821412379896, -0.95828701195954202,
  -0.95371870736762998, -0.94886297500929995, -0.94370861380841597, -0.93824322804657301,
  -0.93245306872978995, -0.92632312480782297, -0.91983662376296005, -0.91297510324452102,
  -0.90571778061201802, -0.89804150454754395, -0.88992037241675204, -0.88132486525320797,
  -0.87222154739013402, -0.86257228946454301, -0.85233275096748695, -0.84145167561371903,
  -0.829868603695743, -0.81751135907541606, -0.80429316744824397, -0.79010727279973603,
  -0.77481971114457104, -0.75825905107666502, -0.74019833811978297, -0.72032557747821402,
  -0.69819125411528604, -0.67310101117934795, -0.64387307846652198, -0.60815128637891003,
  -0.55942417527073396, -0.39815015057894898, -0.037005450437059301,
};

static int g_median_odd_fix = 0;
void wh_set_median_odd_fix(int on) { g_median_odd_fix = on ? 1 : 0; }

struct wh_ctx {
  int F, nh, nhp, nb, L;
  double h0[64];
  fftw_complex *H, *G;   /* nhp*nb half spectra of the analysis / synthesis filter banks */
  int *shift;            /* [nb] circshift of the OWT (and of the reconstruction) */
  fftw_plan r2c, c2r;
};

int wh_ctx_nbands(const wh_ctx *c) { return c ? c->nb : -1; }

static int log2_exact(long n) {
  int k = 0;
  if (n < 1) return -1;
  while ((1L << k) < n) k++;
  return (1L << k) == n ? k : -1;
}
static int floor_log2(int x) { int k = -1; while (x > 0) { x >>= 1; k++; } return k; }

/* fft(taps, F) as Octave computes it for real input: r2c, then conjugate fill of the upper half. */
static void full_spectrum(const wh_ctx *c, const double *taps, int n, double complex *out,
                          double *tr, fftw_complex *tc) {
  int F = c->F;
  memset(tr, 0, (size_t)F * sizeof(double));
  memcpy(tr, taps, (size_t)n * sizeof(double));
  fftw_execute_dft_r2c(c->r2c, tr, tc);
  for (int k = 0; k <= F / 2; k++) out[k] = tc[k];
  for (int k = F / 2 + 1; k < F; k++) out[k] = conj(tc[F - k]);
}

/* GL = [GL(1:2:end) ; GL(1:2:end)] */
static void decimate(double complex *a, double complex *tmp, int F) {
  for (int k = 0; k < F / 2; k++) tmp[k] = a[2 * k];
  for (int k = 0; k < F / 2; k++) { a[k] = tmp[k]; a[k + F / 2] = tmp[k]; }
}

wh_ctx *wh_ctx_new(int F, const double *h0, int L) {
  int lf = log2_exact(F);
  /* NASA zero-pads the filter to F, so F >= L; with fewer than 2 bands there is nothing to sum
   * (compute_statistics_time_series uses bands 1 .. nBands-1) */
  if (lf < 0 || !h0 || L < 2 || L > 64 || F < L) return NULL;
  int nb = lf - floor_log2(L) + 1;   /* get(waveletObject, 'nBands') */
  if (nb < 2) return NULL;
  wh_ctx *c = calloc(1, sizeof *c);
  if (!c) return NULL;
  c->F = F; c->nh = F / 2 + 1; c->nhp = (c->nh + 3) & ~3; c->nb = nb; c->L = L;
  memcpy(c->h0, h0, (size_t)L * sizeof(double));
  double *tr = fftw_malloc((size_t)F * sizeof(double));
  fftw_complex *tc = fftw_malloc((size_t)c->nhp * sizeof(fftw_complex));
  double complex *HL = malloc((size_t)F * sizeof *HL), *HH = malloc((size_t)F * sizeof *HH);
  double complex *GL = malloc((size_t)F * sizeof *GL), *GH = malloc((size_t)F * sizeof *GH);
  double complex *GLp = malloc((size_t)F * sizeof *GLp), *HLp = malloc((size_t)F * sizeof *HLp);
  double complex *tmp = malloc((size_t)F * sizeof *tmp);
  c->H = fftw_malloc((size_t)c->nhp * nb * sizeof(fftw_complex));
  c->G = fftw_malloc((size_t)c->nhp * nb * sizeof(fftw_complex));
  c->shift = malloc((size_t)nb * sizeof(int));
  int ok = tr && tc && HL && HH && GL && GH && GLp && HLp && tmp && c->H && c->G && c->shift;
  if (ok) {
    c->r2c = fftw_plan_dft_r2c_1d(F, tr, tc, FFTW_ESTIMATE);
    c->c2r = fftw_plan_dft_c2r_1d(F, tc, tr, FFTW_ESTIMATE);
    ok = c->r2c && c->c2r;
  }
  if (ok) {
    /* set_filter_banks.m */
    double h1[64], g0[64], g1[64];
    for (int n = 0; n < L; n++) h1[n] = h0[L - 1 - n] * ((n & 1) ? -1.0 : 1.0);
    for (int n = 0; n < L; n++) g0[n] = h0[L - 1 - n];
    for (int n = 0; n < L; n++) g1[n] = h1[L - 1 - n];
    full_spectrum(c, h0, L, HL, tr, tc);
    full_spectrum(c, h1, L, HH, tr, tc);
    full_spectrum(c, g0, L, GL, tr, tc);
    full_spectrum(c, g1, L, GH, tr, tc);
    for (int k = 0; k < F; k++) { GLp[k] = 1.0; HLp[k] = 1.0; }
    for (int b = 0; b < nb; b++) {
      if (b == nb - 1) for (int k = 0; k < F; k++) { HH[k] = 1.0; GH[k] = 1.0; }
      for (int k = 0; k < c->nh; k++) {
        c->G[(size_t)b * c->nhp + k] = GH[k] * GLp[k];
        c->H[(size_t)b * c->nhp + k] = HH[k] * HLp[k];
      }
      for (int k = 0; k < F; k++) { GLp[k] = GLp[k] * GL[k]; HLp[k] = HLp[k] * HL[k]; }
      decimate(GL, tmp, F); decimate(HL, tmp, F); decimate(GH, tmp, F); decimate(HH, tmp, F);
      int si = (b + 1 < nb - 1) ? b + 1 : nb - 1;   /* min(iBand, nBands-1) */
      c->shift[b] = (L - 1) << (si - 1);            /* filterLength*2^(si-1) - 2^(si-1) */
    }
  }
  fftw_free(tr); fftw_free(tc);
  free(HL); free(HH); free(GL); free(GH); free(GLp); free(HLp); free(tmp);
  if (!ok) { wh_ctx_free(c); return NULL; }
  return c;
}

void wh_ctx_free(wh_ctx *c) {
  if (!c) return;
  if (c->r2c) fftw_destroy_plan(c->r2c);
  if (c->c2r) fftw_destroy_plan(c->c2r);
  fftw_free(c->H); fftw_free(c->G); free(c->shift); free(c);
}

/* ---------------------------------------------------------------- quarter layout */

int wh_layout_init(wh_layout *lay, const int *qlabel, int n_cad) {
  memset(lay, 0, sizeof *lay);
  if (!qlabel || n_cad <= 0) return -1;
  int maxlab = -1;
  for (int i = 0; i < n_cad; i++) {
    if (qlabel[i] < -1 || qlabel[i] > 1000000) return -1;
    if (qlabel[i] > maxlab) maxlab = qlabel[i];
  }
  int *cnt = calloc((size_t)maxlab + 2, sizeof(int));
  if (!cnt) return -1;
  for (int i = 0; i < n_cad; i++) if (qlabel[i] >= 0) cnt[qlabel[i]]++;
  int nq = 0, longest = 0;
  for (int l = 0; l <= maxlab; l++) if (cnt[l]) { nq++; if (cnt[l] > longest) longest = cnt[l]; }
  lay->n_cad = n_cad; lay->nq = nq;
  lay->label = malloc((size_t)(nq ? nq : 1) * sizeof(int));
  lay->len = malloc((size_t)(nq ? nq : 1) * sizeof(int));
  lay->off = malloc((size_t)(nq + 1) * sizeof(int));
  int total = 0;
  for (int l = 0; l <= maxlab; l++) total += cnt[l];
  lay->idx = malloc((size_t)(total ? total : 1) * sizeof(int));
  int *slot = calloc((size_t)maxlab + 2, sizeof(int));   /* label -> quarter number + 1 */
  if (!lay->label || !lay->len || !lay->off || !lay->idx || !slot) {
    free(cnt); free(slot); wh_layout_free(lay); return -1;
  }
  int q = 0, o = 0;
  for (int l = 0; l <= maxlab; l++) if (cnt[l]) {
    lay->label[q] = l; lay->len[q] = cnt[l]; lay->off[q] = o; o += cnt[l]; slot[l] = ++q;
  }
  lay->off[nq] = o;
  int *fillpos = calloc((size_t)(nq ? nq : 1), sizeof(int));
  if (!fillpos) { free(cnt); free(slot); wh_layout_free(lay); return -1; }
  for (int i = 0; i < n_cad; i++) if (qlabel[i] >= 0) {
    int qq = slot[qlabel[i]] - 1;
    lay->idx[lay->off[qq] + fillpos[qq]++] = i;
  }
  long F = 1;
  while (F < longest) F <<= 1;   /* 2^nextpow2(max(quarterLengths)) */
  lay->F = (int)F;
  free(cnt); free(slot); free(fillpos);
  return 0;
}

void wh_layout_free(wh_layout *lay) {
  if (!lay) return;
  free(lay->label); free(lay->len); free(lay->off); free(lay->idx);
  memset(lay, 0, sizeof *lay);
}

/* ---------------------------------------------------------------- small helpers */

/* Octave's linspace (symmetric construction from both ends). */
static void linspace_oct(double x1, double x2, int n, double *out) {
  if (n < 1) return;
  if (n == 1) { out[0] = x2; return; }
  if (x1 == x2) { for (int i = 0; i < n; i++) out[i] = x2; return; }
  out[0] = x1; out[n - 1] = x2;
  double delta = (x2 - x1) / (n - 1);
  int n2 = n / 2;
  for (int i = 1; i < n2; i++) { out[i] = x1 + i * delta; out[n - 1 - i] = x2 - i * delta; }
  if (n % 2 == 1) out[n2] = (x1 == -x2) ? 0.0 : (x1 + x2) / 2;
}

/* narrow_sigmoid in fill_missing_quarters_via_reflection.m (n >= 20). */
static int narrow_sigmoid(int n, double *y) {
  const double frac = 0.1;
  int ns = (int)round(n * frac);
  int ones = (int)round(n * ((1 - frac) / 2.0));
  if (ns < 2) return -1;   /* sigmoid(): 'Too few points to generate sigmoid' */
  int len = 2 * ones + ns, cap = len + 2 * abs(n - len) + 4;
  double *buf = malloc((size_t)cap * sizeof(double));
  if (!buf) return -1;
  int lo = abs(n - len) + 1, hi = lo;   /* buf[lo..hi) holds the vector */
  for (int i = 0; i < ones; i++) buf[hi++] = 0.0;
  double step = (10 - (-10)) / (double)(ns - 1);   /* x = -10:step:10 (Octave range) */
  for (int i = 0; i < ns; i++) {
    double x = (i == 0) ? -10.0 : -10.0 + i * step;
    if (i == ns - 1) { x = -10.0 + (ns - 1) * step; if (x > 10.0) x = 10.0; }
    buf[hi++] = 1.0 / (1.0 + exp(-x));
  }
  for (int i = 0; i < ones; i++) buf[hi++] = 1.0;
  int off = n - len, toggle = 1;
  for (int i = 0; i < abs(off); i++) {
    if (off > 0) { if (toggle) buf[--lo] = 0.0; else buf[hi++] = 1.0; }
    else         { if (toggle) lo++; else hi--; }
    toggle = !toggle;
  }
  memcpy(y, buf + lo, (size_t)n * sizeof(double));
  free(buf);
  return (hi - lo == n) ? 0 : -1;
}

/* fill_missing_quarters_via_reflection(col, [false(len); true(F-len)]) with no astrophysical
 * events: fills col[len..F-1]. col[len..F-1] must be 0 on entry (extend_flux zero-initialises).
 * Reproduces NASA's data windows, which include one gap sample at each end ([F, F+len] on the
 * left and [2F+1, 2F+len+1] on the right of the tripled series). */
static int reflect_fill(double *col, int len, int F) {
  int G = F - len, m = len + 1;
  if (G <= 0) return 0;
  double *L0 = malloc((size_t)m * sizeof(double)), *R0 = malloc((size_t)m * sizeof(double));
  double *lw = malloc((size_t)G * sizeof(double)), *rw = malloc((size_t)G * sizeof(double));
  double *P = malloc((size_t)2 * m * sizeof(double)), *Q = malloc((size_t)2 * m * sizeof(double));
  int rc = 0;
  if (!L0 || !R0 || !lw || !rw || !P || !Q) { rc = -1; goto out; }
  L0[0] = col[F - 1];                                  /* gap sample at F (1-based) */
  for (int i = 0; i < len; i++) L0[i + 1] = col[i];
  R0[0] = col[len];                                    /* gap sample at 2F+len+1, flipped first */
  for (int i = 0; i < len; i++) R0[i + 1] = col[len - 1 - i];
  for (int i = 0; i < m; i++) { P[i] = L0[m - 1 - i]; P[m + i] = L0[i]; }  /* flip, then not */
  for (int i = 0; i < m; i++) { Q[i] = R0[m - 1 - i]; Q[m + i] = R0[i]; }
  if (G < 20) { linspace_oct(1, 0, G, lw); linspace_oct(0, 1, G, rw); }
  else {
    if (narrow_sigmoid(G, rw)) { rc = -1; goto out; }
    for (int i = 0; i < G; i++) lw[i] = rw[G - 1 - i];
  }
  for (int i = 0; i < G; i++) {
    double left = P[i % (2 * m)];
    double right = Q[(G - 1 - i) % (2 * m)];             /* rightFill = flipud(fill(1:G)) */
    col[len + i] = right * rw[i] + left * lw[i];
  }
out:
  free(L0); free(R0); free(lw); free(rw); free(P); free(Q);
  return rc;
}

/* LSD radix sort of 64-bit keys carrying indices (stable: ties keep index order). */
static int radix_order(const uint64_t *key, int n, int *order) {
  int *tmp = malloc((size_t)n * sizeof(int));
  uint64_t *k1 = malloc((size_t)n * sizeof(uint64_t)), *k2 = malloc((size_t)n * sizeof(uint64_t));
  int *cnt = malloc(65537 * sizeof(int));
  if (!tmp || !k1 || !k2 || !cnt) { free(tmp); free(k1); free(k2); free(cnt); return -1; }
  for (int i = 0; i < n; i++) { order[i] = i; k1[i] = key[i]; }
  int *src = order, *dst = tmp;
  uint64_t *ks = k1, *kd = k2;
  for (int pass = 0; pass < 4; pass++) {
    int sh = 16 * pass;
    memset(cnt, 0, 65537 * sizeof(int));
    for (int i = 0; i < n; i++) cnt[((ks[i] >> sh) & 0xFFFF) + 1]++;
    for (int d = 0; d < 65536; d++) cnt[d + 1] += cnt[d];
    for (int i = 0; i < n; i++) {
      int p = cnt[(ks[i] >> sh) & 0xFFFF]++;
      dst[p] = src[i]; kd[p] = ks[i];
    }
    int *t = src; src = dst; dst = t;
    uint64_t *u = ks; ks = kd; kd = u;
  }
  /* 4 passes: result is back in `order` */
  free(tmp); free(k1); free(k2); free(cnt);
  return 0;
}
static uint64_t dkey(double x) {   /* order-preserving map of a (non-NaN) double */
  uint64_t u;
  memcpy(&u, &x, sizeof u);
  return (u >> 63) ? ~u : (u | 0x8000000000000000ULL);
}

static double median_sorted(const double *s, int n) {   /* MATLAB median of sorted data */
  if (n <= 0) return NAN;
  return (n % 2) ? s[n / 2] : (s[n / 2 - 1] + s[n / 2]) / 2;
}
static int cmp_dbl(const void *a, const void *b) {
  double x = *(const double *)a, y = *(const double *)b;
  return (x > y) - (x < y);
}
static double median_copy(const double *x, int n, double *scratch) {
  memcpy(scratch, x, (size_t)n * sizeof(double));
  qsort(scratch, (size_t)n, sizeof(double), cmp_dbl);
  return median_sorted(scratch, n);
}

/* Fenwick tree over value ranks: k-th smallest of a sliding window. */
static inline void bit_add(int *t, int n, int i, int d) { for (i++; i <= n; i += i & -i) t[i] += d; }
static inline int bit_kth(const int *t, int n, int top, int k) {
  int pos = 0, rem = k + 1;
  for (int step = top; step > 0; step >>= 1) {
    int nx = pos + step;
    if (nx <= n && t[nx] < rem) { pos = nx; rem -= t[nx]; }
  }
  return pos;
}

/* median_filter.c on the circularly extended series, restricted to the outputs moving_circular_mad
 * keeps: out[t] = select((W-1)/2) over x[(t-a .. t+c) mod n], a = (W-1)/2, c = W-1-a, W < n. */
static void sliding_select(int n, int W, const int *rank, const double *sorted, int *tree,
                           double *out) {
  int a = (W - 1) / 2, c = W - 1 - a, top = 1;
  while (top * 2 <= n) top *= 2;
  memset(tree, 0, (size_t)(n + 1) * sizeof(int));
  for (int j = -a; j <= c; j++) bit_add(tree, n, rank[((j % n) + n) % n], 1);
  for (int t = 0; t < n; t++) {
    out[t] = sorted[bit_kth(tree, n, top, a)];
    if (t + 1 < n) {
      bit_add(tree, n, rank[(((t - a) % n) + n) % n], -1);
      bit_add(tree, n, rank[(t + 1 + c) % n], 1);
    }
  }
}

static int rank_of(const double *v, int n, int use_abs, int *rank, double *sorted) {
  uint64_t *key = calloc((size_t)(n > 0 ? n : 1), sizeof(uint64_t));   /* calloc: quiets -Wmaybe-uninitialized */
  int *order = malloc((size_t)(n > 0 ? n : 1) * sizeof(int));
  if (!key || !order) { free(key); free(order); return -1; }
  for (int i = 0; i < n; i++) key[i] = dkey(use_abs ? fabs(v[i]) : v[i]);
  int rc = radix_order(key, n, order);
  if (!rc) for (int r = 0; r < n; r++) {
    rank[order[r]] = r;
    sorted[r] = use_abs ? fabs(v[order[r]]) : v[order[r]];
  }
  free(key); free(order);
  return rc;
}

/* ---------------------------------------------------------------- transforms */

/* overcomplete_wavelet_transform of one F-sample column: out is F*nb. */
static void owt(const wh_ctx *c, const double *x, double *out, double *tr, fftw_complex *X,
                fftw_complex *Y) {
  int F = c->F;
  const double inv = 1.0 / F;
  fftw_execute_dft_r2c(c->r2c, (double *)x, X);
  for (int b = 0; b < c->nb; b++) {
    const fftw_complex *Hb = c->H + (size_t)b * c->nhp;
    for (int k = 0; k < c->nh; k++) Y[k] = X[k] * Hb[k];
    fftw_execute_dft_c2r(c->c2r, Y, tr);
    int sh = c->shift[b] % F;
    double *o = out + (size_t)b * F;
    for (int k = 0; k < F; k++) { int j = k + sh; if (j >= F) j -= F; o[k] = tr[j] * inv; }
  }
}

void wh_star_free(wh_star *s) {
  if (!s) return;
  wh_layout_free(&s->lay);
  fftw_free(s->ext); fftw_free(s->ext_clean); fftw_free(s->xc); fftw_free(s->xw);
  free(s->rank_abs); free(s->sorted_abs); free(s->gmad_last); free(s->outlier); free(s->fill);
  memset(s, 0, sizeof *s);
}

int wh_star_init(wh_star *s, const wh_ctx *ctx, const double *flux, const int *qlabel, int n_cad,
                 const unsigned char *outlier, const double *fill_values, int n_fill) {
  memset(s, 0, sizeof *s);
  if (!ctx || !flux || !qlabel || !outlier || n_cad <= 0 || n_fill < 0) return -1;
  for (int i = 0; i < n_cad; i++) if (!isfinite(flux[i])) return -1;   /* set_extended_flux */
  if (wh_layout_init(&s->lay, qlabel, n_cad)) return -1;
  const wh_layout *L = &s->lay;
  int F = ctx->F, nb = ctx->nb, nq = L->nq;
  /* With n_cad == F, NASA's extend_flux skips the per-quarter extension whenever the sizes match,
   * which is coherent only if a single quarter covers every cadence (then it is the len == F copy
   * below); with gaps or several quarters NASA's own indexing misaligns, so refuse those. */
  if (nq == 0 || L->F != F || (n_cad == F && (nq != 1 || L->len[0] != F))) { wh_star_free(s); return -1; }
  s->ctx = ctx; s->nb = nb;
  /* set_outlier_vectors + set_extended_flux: fill values match the outliers one to one; outliers
   * outside the quarters (label -1) are dropped together with their fill values. */
  int nout = 0;
  for (int i = 0; i < n_cad; i++) nout += outlier[i] ? 1 : 0;
  if (nout > 0 && (n_fill != nout || !fill_values)) { wh_star_free(s); return -1; }
  s->outlier = calloc((size_t)n_cad, 1);
  s->fill = calloc((size_t)n_cad, sizeof(double));
  size_t col = (size_t)F * nq, coef = (size_t)F * nb * nq;
  s->ext = fftw_malloc(col * sizeof(double));
  s->ext_clean = fftw_malloc(col * sizeof(double));
  s->xc = fftw_malloc(coef * sizeof(double));
  s->xw = fftw_malloc(coef * sizeof(double));
  s->rank_abs = malloc(coef * sizeof(int));
  s->sorted_abs = malloc(coef * sizeof(double));
  s->gmad_last = malloc((size_t)nq * sizeof(double));
  double *filled = malloc((size_t)n_cad * sizeof(double));
  double *tr = fftw_malloc((size_t)F * sizeof(double));
  fftw_complex *X = fftw_malloc((size_t)ctx->nhp * sizeof(fftw_complex));
  fftw_complex *Y = fftw_malloc((size_t)ctx->nhp * sizeof(fftw_complex));
  double *scratch = malloc((size_t)F * sizeof(double));
  int rc = -1;
  if (!s->outlier || !s->fill || !s->ext || !s->ext_clean || !s->xc || !s->xw || !s->rank_abs ||
      !s->sorted_abs || !s->gmad_last || !filled || !tr || !X || !Y || !scratch) goto done;
  for (int i = 0, k = 0; i < n_cad; i++) if (outlier[i]) {
    if (qlabel[i] != -1) { s->outlier[i] = 1; s->fill[i] = fill_values[k]; }
    k++;
  }
  /* extend_flux (noiseEstimationByQuarterEnabled, doZeroPadding = false) */
  for (int i = 0; i < n_cad; i++) filled[i] = s->outlier[i] ? s->fill[i] : flux[i];
  for (int q = 0; q < nq; q++) {
    double *e = s->ext + (size_t)q * F;
    const int *idx = L->idx + L->off[q];
    int len = L->len[q];
    if (len != F) {
      for (int i = 0; i < len; i++) e[i] = filled[idx[i]];
      for (int i = len; i < F; i++) e[i] = 0.0;
      if (reflect_fill(e, len, F)) goto done;
    }
    for (int i = 0; i < len; i++) e[i] = flux[idx[i]];
    /* remove_outliers: in-quarter outliers take their fill values */
    double *ec = s->ext_clean + (size_t)q * F;
    memcpy(ec, e, (size_t)F * sizeof(double));
    for (int i = 0; i < len; i++) if (s->outlier[idx[i]]) ec[i] = s->fill[idx[i]];
  }
  for (int q = 0; q < nq; q++) {
    owt(ctx, s->ext + (size_t)q * F, s->xc + (size_t)q * nb * F, tr, X, Y);
    owt(ctx, s->ext_clean + (size_t)q * F, s->xw + (size_t)q * nb * F, tr, X, Y);
  }
  /* duration-independent parts of moving_circular_mad: ranks of |coefficients| per column, and the
   * whole-column MAD of the last band (the only band whose median is subtracted) */
  for (int q = 0; q < nq; q++) {
    for (int b = 0; b < nb; b++) {
      size_t o = ((size_t)q * nb + b) * F;
      for (int k = 0; k < F; k++) if (!isfinite(s->xw[o + k])) goto done;
      if (rank_of(s->xw + o, F, 1, s->rank_abs + o, s->sorted_abs + o)) goto done;
    }
    const double *v = s->xw + ((size_t)q * nb + nb - 1) * F;
    double med = median_copy(v, F, scratch);
    for (int k = 0; k < F; k++) scratch[k] = fabs(v[k] - med);
    qsort(scratch, (size_t)F, sizeof(double), cmp_dbl);
    s->gmad_last[q] = median_sorted(scratch, F);
  }
  rc = 0;
done:
  free(filled); fftw_free(tr); fftw_free(X); fftw_free(Y); free(scratch);
  if (rc) wh_star_free(s);
  return rc;
}

/* ---------------------------------------------------------------- whitening coefficients */

int wh_whitening_coefficients(const wh_star *s, int vwin, double *w) {
  if (!s || !s->ctx || !w || vwin <= 0) return -1;
  int F = s->ctx->F, nb = s->nb, nq = s->lay.nq;
  int *tree = malloc((size_t)(F + 1) * sizeof(int));
  double *mad = malloc((size_t)F * sizeof(double));
  double *dev = malloc((size_t)F * sizeof(double));
  double *srt = malloc((size_t)F * sizeof(double));
  int *rk = malloc((size_t)F * sizeof(int));
  int rc = -1;
  if (!tree || !mad || !dev || !srt || !rk) goto done;
  for (int q = 0; q < nq; q++) for (int b = 0; b < nb; b++) {
    size_t o = ((size_t)q * nb + b) * F;
    const double *v = s->xw + o;
    int subtract = (b == nb - 1);                /* subtractMedianFlag */
    double navg = (double)vwin * ldexp(1.0, b);  /* varianceWindowCadences * 2^(iBand-1) */
    if (navg < F) {
      int W = navg > WH_MEDFILT_LIMIT ? WH_MEDFILT_LIMIT : (int)navg;
      int Wf = (g_median_odd_fix && W % 2 == 0) ? W - 1 : W;
      if (Wf < 3) goto done;                     /* median_filter.c: window must be > 2 */
      if (!subtract) {
        sliding_select(F, Wf, s->rank_abs + o, s->sorted_abs + o, tree, mad);
      } else {
        if (rank_of(v, F, 0, rk, srt)) goto done;
        sliding_select(F, Wf, rk, srt, tree, dev);           /* moving median */
        for (int k = 0; k < F; k++) dev[k] = fabs(v[k] - dev[k]);
        if (rank_of(dev, F, 0, rk, srt)) goto done;
        sliding_select(F, Wf, rk, srt, tree, mad);
      }
    } else {
      double m = subtract ? s->gmad_last[q] : median_sorted(s->sorted_abs + o, F);
      for (int k = 0; k < F; k++) mad[k] = m;
    }
    for (int k = 0; k < F; k++) w[o + k] = pow(mad[k] / 0.6745, -2.0);
  }
  /* bad-band replacement */
  for (int q = 0; q < nq; q++) {
    double mean[64], good[64], adev[64];
    int ng = 0, suspect[64];
    for (int b = 0; b < nb; b++) {
      const double *wb = w + ((size_t)q * nb + b) * F;
      double sum = 0.0;
      for (int k = 0; k < F; k++) sum += wb[k];
      mean[b] = sum / F;
      suspect[b] = 50.0 * 2 * ldexp(1.0, b + 1) >= F;   /* waveletSupportInCadences >= nCadences */
      if (!suspect[b]) good[ng++] = mean[b];
    }
    double overall = NAN, sd = NAN;
    if (ng > 0) {
      qsort(good, (size_t)ng, sizeof(double), cmp_dbl);
      overall = median_sorted(good, ng);
      for (int i = 0; i < ng; i++) adev[i] = fabs(good[i] - overall);
      qsort(adev, (size_t)ng, sizeof(double), cmp_dbl);
      sd = 1.4826 * median_sorted(adev, ng);
    }
    for (int b = 0; b < nb; b++) if (suspect[b] && mean[b] - overall > 6.0 * sd) {
      double *wb = w + ((size_t)q * nb + b) * F;
      for (int k = 0; k < F; k++) wb[k] = overall;
    }
  }
  rc = 0;
done:
  free(tree); free(mad); free(dev); free(srt); free(rk);
  return rc;
}

/* ---------------------------------------------------------------- trial pulses */

int wh_pulse_width(double cph, double hours) { return (int)round(cph * hours); }
int wh_variance_window(int width, double mult) { return (int)floor(width * mult); }

/* interp1(1:m, y, xq, 'spline'): not-a-knot cubic spline on unit-spaced knots. */
static int spline_unit(const double *y, int m, const double *xq, int nq, double *out) {
  if (m < 4) return -1;
  double *M = calloc((size_t)m, sizeof(double)), *cp = malloc((size_t)m * sizeof(double));
  double *dp = malloc((size_t)m * sizeof(double));
  if (!M || !cp || !dp) { free(M); free(cp); free(dp); return -1; }
  /* M_1 = d_1 and M_{m-2} = d_{m-2} follow from the not-a-knot conditions with unit spacing */
  M[1] = y[2] - 2 * y[1] + y[0];
  M[m - 2] = y[m - 1] - 2 * y[m - 2] + y[m - 3];
  int n = m - 4;   /* unknowns M_2 .. M_{m-3} */
  if (n > 0) {
    for (int i = 0; i < n; i++) {
      int j = i + 2;
      double rhs = 6 * (y[j + 1] - 2 * y[j] + y[j - 1]);
      if (i == 0) rhs -= M[1];
      if (i == n - 1) rhs -= M[m - 2];
      double denom = 4 - (i ? cp[i - 1] : 0);
      cp[i] = 1 / denom;
      dp[i] = (rhs - (i ? dp[i - 1] : 0)) / denom;
    }
    for (int i = n - 1; i >= 0; i--) M[i + 2] = dp[i] - (i < n - 1 ? cp[i] * M[i + 3] : 0);
  }
  M[0] = 2 * M[1] - M[2];
  M[m - 1] = 2 * M[m - 2] - M[m - 3];
  for (int i = 0; i < nq; i++) {
    double x = xq[i] - 1.0;               /* 0-based knot coordinate */
    int j = (int)floor(x);
    if (j < 0) j = 0;
    if (j > m - 2) j = m - 2;
    double t = x - j, u = 1 - t;
    out[i] = M[j] * u * u * u / 6 + M[j + 1] * t * t * t / 6 + (y[j] - M[j] / 6) * u +
             (y[j + 1] - M[j + 1] / 6) * t;
  }
  free(M); free(cp); free(dp);
  return 0;
}

int wh_trial_pulses(int width, double *p, int *plen) {
  if (width < 1 || !p || !plen) return -1;
  const int m = WH_POLYFIT_LEN;
  double *xq = malloc((size_t)width * sizeof(double)), *base = malloc((size_t)width * sizeof(double));
  if (!xq || !base) { free(xq); free(base); return -1; }
  double step = (double)(m - 1) / width, start = (double)(m - 1) / (2.0 * width) + 1;
  for (int k = 0; k < width; k++) xq[k] = (k == 0) ? start : start + k * step;   /* start:step:m */
  int rc = spline_unit(wh_master_pulse, m, xq, width, base);
  if (!rc) {
    double mn = base[0];
    for (int k = 1; k < width; k++) if (base[k] < mn) mn = base[k];
    for (int k = 0; k < width; k++) base[k] = base[k] / fabs(mn);
    int st = width + 1;
    double f1[3], f2[3];
    for (int j = 0; j < 3; j++) f1[j] = 1 - (double)j / 3;   /* 1 - (0:2)/3 */
    for (int j = 0; j < 3; j++) f2[j] = 1 - (double)(3 - j) / 3;   /* fliplr(1 - (0:3)/3), last dropped */
    double *p0 = p, *p1 = p + st, *p2 = p + 2 * st;
    for (int k = 0; k < width; k++) { p0[k] = base[k]; p1[k] = base[k]; p2[k + 1] = base[k]; }
    p0[width] = 0.0;
    p1[width] = p1[width - 1];
    p2[0] = p2[1];
    p0[0] *= f1[0]; p1[0] *= f1[1]; p2[0] *= f1[2];
    p0[width] *= f2[0]; p1[width] *= f2[1]; p2[width] *= f2[2];
    plen[0] = width; plen[1] = width + 1; plen[2] = width + 1;
  }
  free(xq); free(base);
  return rc;
}

/* ---------------------------------------------------------------- statistics */

static int any_nonfinite(const double *a, size_t n) {
  for (size_t i = 0; i < n; i++) if (!isfinite(a[i])) return 1;
  return 0;
}

/* compute_statistics_time_series for npulse pulses sharing one shift; corr/norm are npulse*n_cad. */
static int statistics_multi(const wh_star *s, const double *w, int npulse, const double *const *pulse,
                            const int *plen, int shift, double *corr, double *norm) {
  const wh_ctx *c = s->ctx;
  int F = c->F, nb = s->nb, nq = s->lay.nq, n_cad = s->lay.n_cad, nh = c->nh, nhp = c->nhp;
  const double inv = 1.0 / F;
  for (int j = 0; j < npulse; j++) if (plen[j] < 1 || plen[j] > F) return -1;
  int nbs = nb - 1;   /* bands 1 .. nBands-1 */
  fftw_complex *FS1 = fftw_malloc((size_t)npulse * nbs * nhp * sizeof(fftw_complex));
  fftw_complex *FS2 = fftw_malloc((size_t)npulse * nbs * nhp * sizeof(fftw_complex));
  fftw_complex *X = fftw_malloc((size_t)nhp * sizeof(fftw_complex));
  fftw_complex *Y = fftw_malloc((size_t)nhp * sizeof(fftw_complex));
  fftw_complex *Wf = fftw_malloc((size_t)nhp * sizeof(fftw_complex));
  fftw_complex *XWf = fftw_malloc((size_t)nhp * sizeof(fftw_complex));
  double *sb = fftw_malloc((size_t)F * nb * sizeof(double));
  double *tr = fftw_malloc((size_t)F * sizeof(double));
  double *tmp = fftw_malloc((size_t)F * sizeof(double));
  int rc = -1;
  if (!FS1 || !FS2 || !X || !Y || !Wf || !XWf || !sb || !tr || !tmp) goto done;
  for (int j = 0; j < npulse; j++) {
    /* trialTransitPulse zero-padded to length(x); its OWT (doZeroPadding: no extension) */
    memset(tmp, 0, (size_t)F * sizeof(double));
    memcpy(tmp, pulse[j], (size_t)plen[j] * sizeof(double));
    owt(c, tmp, sb, tr, X, Y);
    for (int b = 0; b < nbs; b++) {
      const double *sv = sb + (size_t)b * F;
      for (int k = 0; k < F; k++) tmp[k] = sv[F - 1 - k] * sv[F - 1 - k];   /* flipud(s.^2) */
      fftw_execute_dft_r2c(c->r2c, tmp, FS2 + ((size_t)j * nbs + b) * nhp);
      for (int k = 0; k < F; k++) tmp[k] = sv[F - 1 - k];                    /* flipud(s) */
      fftw_execute_dft_r2c(c->r2c, tmp, FS1 + ((size_t)j * nbs + b) * nhp);
    }
  }
  memset(corr, 0, (size_t)npulse * n_cad * sizeof(double));
  memset(norm, 0, (size_t)npulse * n_cad * sizeof(double));
  int sl = ((shift % F) + F) % F;
  for (int q = 0; q < nq; q++) {
    const int *idx = s->lay.idx + s->lay.off[q];
    int len = s->lay.len[q];
    for (int b = 0; b < nbs; b++) {
      const double *wq = w + ((size_t)q * nb + b) * F;
      const double *xq = s->xc + ((size_t)q * nb + b) * F;
      memcpy(tmp, wq, (size_t)F * sizeof(double));     /* caller's w may not be FFTW-aligned */
      fftw_execute_dft_r2c(c->r2c, tmp, Wf);                                 /* circfilt: fft(x) */
      for (int k = 0; k < F; k++) tmp[k] = xq[k] * wq[k];
      fftw_execute_dft_r2c(c->r2c, tmp, XWf);
      double fac = ldexp(1.0, -(b + 1));                                     /* 2^-min(iBand, nBands-1) */
      for (int j = 0; j < npulse; j++) {
        const fftw_complex *f2 = FS2 + ((size_t)j * nbs + b) * nhp;
        const fftw_complex *f1 = FS1 + ((size_t)j * nbs + b) * nhp;
        double *cj = corr + (size_t)j * n_cad, *nj = norm + (size_t)j * n_cad;
        for (int k = 0; k < nh; k++) Y[k] = f2[k] * Wf[k];
        fftw_execute_dft_c2r(c->c2r, Y, tr);
        for (int i = 0; i < len; i++) {                                      /* circshift(., shift) */
          int src = i - sl; if (src < 0) src += F;
          nj[idx[i]] = nj[idx[i]] + (tr[src] * inv) * fac;
        }
        for (int k = 0; k < nh; k++) Y[k] = f1[k] * XWf[k];
        fftw_execute_dft_c2r(c->c2r, Y, tr);
        for (int i = 0; i < len; i++) {
          int src = i - sl; if (src < 0) src += F;
          cj[idx[i]] = cj[idx[i]] + (tr[src] * inv) * fac;
        }
      }
    }
    for (int j = 0; j < npulse; j++) {
      double *nj = norm + (size_t)j * n_cad;
      for (int i = 0; i < len; i++) nj[idx[i]] = sqrt(nj[idx[i]]);
    }
  }
  rc = 0;
done:
  fftw_free(FS1); fftw_free(FS2); fftw_free(X); fftw_free(Y); fftw_free(Wf); fftw_free(XWf);
  fftw_free(sb); fftw_free(tr); fftw_free(tmp);
  return rc;
}

int wh_statistics(const wh_star *s, const double *w, const double *pulse, int plen, int shift,
                  double *corr, double *norm) {
  if (!s || !s->ctx || !w || !pulse || !corr || !norm) return -1;
  const double *pp[1] = {pulse};
  int pl[1] = {plen};
  int rc = statistics_multi(s, w, 1, pp, pl, shift, corr, norm);
  if (rc) return rc;
  return any_nonfinite(corr, (size_t)s->lay.n_cad) || any_nonfinite(norm, (size_t)s->lay.n_cad);
}

int wh_hires(const wh_star *s, const double *w, int width, double *corr_hr, double *norm_hr) {
  if (!s || !s->ctx || !w || !corr_hr || !norm_hr || width < 1) return -1;
  int n = s->lay.n_cad, st = width + 1, plen[3];
  double *p = malloc((size_t)3 * st * sizeof(double));
  double *cc = malloc((size_t)3 * n * sizeof(double)), *nn = malloc((size_t)3 * n * sizeof(double));
  int rc = -1;
  if (p && cc && nn && !wh_trial_pulses(width, p, plen)) {
    const double *pp[3] = {p, p + st, p + 2 * st};
    int shift = width / 2 + 1;   /* fix(pulseLength/2) + 1 */
    if (!statistics_multi(s, w, 3, pp, plen, shift, cc, nn)) {
      for (int t = 0; t < n; t++) for (int j = 0; j < 3; j++) {
        corr_hr[3 * (size_t)t + j] = cc[(size_t)j * n + t];
        norm_hr[3 * (size_t)t + j] = nn[(size_t)j * n + t];
      }
      rc = any_nonfinite(corr_hr, 3 * (size_t)n) || any_nonfinite(norm_hr, 3 * (size_t)n);
    }
  }
  free(p); free(cc); free(nn);
  return rc;
}

/* ---------------------------------------------------------------- whitened flux, haircut */

int wh_whitened_flux(const wh_star *s, const double *w, double *out) {
  if (!s || !s->ctx || !w || !out) return -1;
  const wh_ctx *c = s->ctx;
  int F = c->F, nb = s->nb, nq = s->lay.nq;
  const double inv = 1.0 / F;
  double *x = fftw_malloc((size_t)F * sizeof(double)), *tr = fftw_malloc((size_t)F * sizeof(double));
  double *rec = malloc((size_t)F * sizeof(double));
  fftw_complex *X = fftw_malloc((size_t)c->nhp * sizeof(fftw_complex));
  int rc = -1;
  if (!x || !tr || !rec || !X) goto done;
  memset(out, 0, (size_t)s->lay.n_cad * sizeof(double));
  for (int q = 0; q < nq; q++) {
    memset(rec, 0, (size_t)F * sizeof(double));
    for (int b = 0; b < nb; b++) {
      const double *xb = s->xc + ((size_t)q * nb + b) * F, *wb = w + ((size_t)q * nb + b) * F;
      int ifac = (b + 1 < nb - 1) ? b + 1 : nb - 1;
      int sh = c->shift[b] % F;
      for (int k = 0; k < F; k++) {                      /* circshift(coeffs .* sqrt(w), -iShift) */
        int j = k + sh; if (j >= F) j -= F;
        x[k] = xb[j] * sqrt(wb[j]);
      }
      fftw_execute_dft_r2c(c->r2c, x, X);
      const fftw_complex *Gb = c->G + (size_t)b * c->nhp;
      for (int k = 0; k < c->nh; k++) X[k] = X[k] * Gb[k];
      fftw_execute_dft_c2r(c->c2r, X, tr);
      double fac = ldexp(1.0, -ifac);
      for (int k = 0; k < F; k++) {                      /* + circshift(y, filterLength-1)*2^-iFactor */
        int j = k - (c->L - 1); if (j < 0) j += F;
        rec[k] = rec[k] + (tr[j] * inv) * fac;
      }
    }
    const int *idx = s->lay.idx + s->lay.off[q];
    for (int i = 0; i < s->lay.len[q]; i++) out[idx[i]] = rec[i];   /* extract_flux */
  }
  rc = 0;
done:
  fftw_free(x); fftw_free(tr); free(rec); fftw_free(X);
  return rc;
}

/* apply_whitening_to_time_series(obj, series, doZeroPadding) for one quarter q (TPS veto port,
 * src/tpsveto.c): in = the quarter's len[q] samples in cadence order; the quarter is extended to F
 * with zeros (zero_pad = 1) or by reflection (fill_missing_quarters_via_reflection, zero_pad = 0),
 * transformed, weighted by sqrt(w) and reconstructed; out gets len[q] samples. The other quarters do
 * not enter (noiseEstimationByQuarterEnabled: each quarter is whitened by itself). */
int wh_whiten_quarter(const wh_star *s, const double *w, int q, const double *in, int zero_pad, double *out) {
  if (!s || !s->ctx || !w || !in || !out || q < 0 || q >= s->lay.nq) return -1;
  const wh_ctx *c = s->ctx;
  int F = c->F, nb = s->nb, len = s->lay.len[q];
  const double inv = 1.0 / F;
  double *e = fftw_malloc((size_t)F * sizeof(double)), *x = fftw_malloc((size_t)F * sizeof(double));
  double *tr = fftw_malloc((size_t)F * sizeof(double)), *co = malloc((size_t)F * nb * sizeof(double));
  double *rec = malloc((size_t)F * sizeof(double));
  fftw_complex *X = fftw_malloc((size_t)c->nhp * sizeof(fftw_complex)), *Y = fftw_malloc((size_t)c->nhp * sizeof(fftw_complex));
  int rc = -1;
  if (!e || !x || !tr || !co || !rec || !X || !Y) goto done;
  for (int i = 0; i < len; i++) e[i] = in[i];
  for (int i = len; i < F; i++) e[i] = 0.0;
  if (!zero_pad && len != F && reflect_fill(e, len, F)) goto done;
  owt(c, e, co, tr, X, Y);
  memset(rec, 0, (size_t)F * sizeof(double));
  for (int b = 0; b < nb; b++) {
    const double *xb = co + (size_t)b * F, *wb = w + ((size_t)q * nb + b) * F;
    int ifac = (b + 1 < nb - 1) ? b + 1 : nb - 1;
    int sh = c->shift[b] % F;
    for (int k = 0; k < F; k++) { int j = k + sh; if (j >= F) j -= F; x[k] = xb[j] * sqrt(wb[j]); }
    fftw_execute_dft_r2c(c->r2c, x, X);
    const fftw_complex *Gb = c->G + (size_t)b * c->nhp;
    for (int k = 0; k < c->nh; k++) X[k] = X[k] * Gb[k];
    fftw_execute_dft_c2r(c->c2r, X, tr);
    double fac = ldexp(1.0, -ifac);
    for (int k = 0; k < F; k++) { int j = k - (c->L - 1); if (j < 0) j += F; rec[k] = rec[k] + (tr[j] * inv) * fac; }
  }
  for (int i = 0; i < len; i++) out[i] = rec[i];
  rc = 0;
done:
  fftw_free(e); fftw_free(x); fftw_free(tr); free(co); free(rec); fftw_free(X); fftw_free(Y);
  return rc;
}

/* identify_positive_outliers (compute_cdpp_time_series.m), local_max as the gate-3b stand-in:
 * interior i with x(i) > x(i-1) and x(i) >= x(i+1). NASA reuses `nCadences` for the number of
 * above-threshold cadences inside the spike-widening loop; that is reproduced (see README). */
int wh_positive_outliers(const double *wf, const double *flux, int n, double thr, int *out) {
  if (n == 0) return 0;                    /* NASA: empty in, empty out */
  if (!wf || !flux || !out || n < 0) return -1;
  int *above = malloc((size_t)n * sizeof(int)), *lm = malloc((size_t)n * sizeof(int));
  unsigned char *ind = calloc((size_t)n, 1);
  int count = -1;
  if (!above || !lm || !ind) goto done;
  int na = 0;
  for (int i = 0; i < n; i++) if (wf[i] >= thr) above[na++] = i;
  int npos = 0;
  if (na > 0) {
    int nl = 0;   /* local_max(-wf), then drop minima with wf > 0 */
    for (int i = 1; i + 1 < n; i++)
      if (-wf[i] > -wf[i - 1] && -wf[i] >= -wf[i + 1] && !(wf[i] > 0)) lm[nl++] = i;
    for (int a = 0; a < na; a++) {
      if (nl == 0) continue;
      int ai = above[a], nd = 0, nu = 0;
      double bd = INFINITY, bu = INFINITY;
      int have_d = 0, have_u = 0;
      for (int k = 0; k < nl; k++) {   /* [~, i] = min(|d| ./ downstream): first minimum; Inf ties -> 1 */
        long d = (long)lm[k] - ai;
        double ad = fabs((double)d);
        double vd = (d >= 0) ? ad : INFINITY, vu = (d <= 0) ? ad : INFINITY;
        if (!have_d || vd < bd) { bd = vd; nd = k; have_d = 1; }
        if (!have_u || vu < bu) { bu = vu; nu = k; have_u = 1; }
      }
      double up = wf[lm[nu]], dn = wf[lm[nd]];
      if (wf[ai] > -up && wf[ai] > -dn) ind[ai] = 1, npos++;
    }
  }
  if (npos > 0) {
    /* spike widening; chunk ends compare against na (NASA's shadowed nCadences) */
    int *pos = malloc((size_t)npos * sizeof(int));
    if (!pos) goto done;
    for (int i = 0, k = 0; i < n; i++) if (ind[i]) pos[k++] = i;
    unsigned char *mark = calloc((size_t)n, 1);
    if (!mark) { free(pos); goto done; }
    for (int k = 0; k < npos; k++) mark[pos[k]] = 1;
    long ncad1 = na;   /* NASA's nCadences here (1-based comparisons below) */
    for (int k = 0; k < npos;) {
      int e = k;
      while (e + 1 < npos && pos[e + 1] == pos[e] + 1) e++;
      long cs = pos[k] + 1, ce = pos[e] + 1;   /* 1-based chunk bounds */
      long ss, se;
      if (cs == 1) ss = 1;
      else {
        long found[2]; int nf = 0;   /* find(fluxDiff(1:cs-1) < 0, 2, 'last') */
        for (long i = cs - 1; i >= 1 && nf < 2; i--) {
          double fd = (i == 1) ? 0.0 : flux[i - 1] - flux[i - 2];
          if (fd < 0) found[nf++] = i;
        }
        if (nf == 0) ss = (cs - 10 > 1) ? cs - 10 : 1;
        else ss = found[nf - 1];   /* first of the (ascending) pair */
        if (cs - ss > 30) ss = cs - 30 + 1;
      }
      if (ce == ncad1) se = ncad1;
      else {
        long found3 = -1; int nf = 0;   /* find(fluxDiff(ce+1:end) > 0, 3, 'first') - 1 + ce */
        for (long i = ce + 1; i <= n && nf < 3; i++) {
          double fd = flux[i - 1] - flux[i - 2];
          if (fd > 0) { found3 = i - 1; nf++; }
        }
        if (nf == 0) se = (ce + 10 < ncad1) ? ce + 10 : ncad1;
        else se = found3;
        if (se - ce > 30) se = ce + 30 - 1;
      }
      for (long i = ss; i <= se; i++) if (i >= 1 && i <= n) mark[i - 1] = 1;
      k = e + 1;
    }
    count = 0;
    for (int i = 0; i < n; i++) if (mark[i]) out[count++] = i;
    free(pos); free(mark);
  } else count = 0;
done:
  free(above); free(lm); free(ind);
  return count;
}

/* ---------------------------------------------------------------- test hooks */

int wh_moving_circular_mad(const double *x, int n, int navg, int subtract, int scale, double *out) {
  if (!x || !out || n < 1 || navg <= 0) return -1;
  for (int i = 0; i < n; i++) if (!isfinite(x[i])) return -1;
  int *tree = malloc((size_t)(n + 1) * sizeof(int)), *rk = malloc((size_t)n * sizeof(int));
  double *srt = malloc((size_t)n * sizeof(double)), *dev = malloc((size_t)n * sizeof(double));
  int rc = -1;
  if (!tree || !rk || !srt || !dev) goto done;
  if (navg < n) {
    int W = navg > WH_MEDFILT_LIMIT ? WH_MEDFILT_LIMIT : navg;
    int Wf = (g_median_odd_fix && W % 2 == 0) ? W - 1 : W;
    if (Wf < 3) goto done;
    if (subtract) {
      if (rank_of(x, n, 0, rk, srt)) goto done;
      sliding_select(n, Wf, rk, srt, tree, dev);
      for (int k = 0; k < n; k++) dev[k] = fabs(x[k] - dev[k]);
    } else for (int k = 0; k < n; k++) dev[k] = fabs(x[k]);
    if (rank_of(dev, n, 0, rk, srt)) goto done;
    sliding_select(n, Wf, rk, srt, tree, out);
  } else {
    double med = subtract ? median_copy(x, n, srt) : 0.0;
    for (int k = 0; k < n; k++) dev[k] = fabs(x[k] - med);
    double m = median_copy(dev, n, srt);
    for (int k = 0; k < n; k++) out[k] = m;
  }
  if (scale) for (int k = 0; k < n; k++) out[k] = out[k] / 0.6745;
  rc = 0;
done:
  free(tree); free(rk); free(srt); free(dev);
  return rc;
}

int wh_owt(const wh_ctx *c, const double *x, double *out) {
  if (!c || !x || !out) return -1;
  double *xa = fftw_malloc((size_t)c->F * sizeof(double)), *tr = fftw_malloc((size_t)c->F * sizeof(double));
  fftw_complex *X = fftw_malloc((size_t)c->nhp * sizeof(fftw_complex));
  fftw_complex *Y = fftw_malloc((size_t)c->nhp * sizeof(fftw_complex));
  int rc = -1;
  if (xa && tr && X && Y) {
    memcpy(xa, x, (size_t)c->F * sizeof(double));
    owt(c, xa, out, tr, X, Y);
    rc = 0;
  }
  fftw_free(xa); fftw_free(tr); fftw_free(X); fftw_free(Y);
  return rc;
}

int wh_reflect_fill(double *col, int len, int F) {
  if (!col || len < 1 || len > F) return -1;
  for (int i = len; i < F; i++) col[i] = 0.0;
  return reflect_fill(col, len, F);
}
