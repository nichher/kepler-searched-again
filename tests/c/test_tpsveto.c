/* Unit tests for the TPS veto port (src/tpsveto.c) and wh_whiten_quarter (src/whiten.c), no fold:
 *  1. wh_whiten_quarter(flux quarter, reflection) == wh_whitened_flux, bit for bit, when the star has no
 *     outliers (both extend the quarter the same way and run the same transform);
 *  2. a periodic box transit train in white noise passes every veto (RS and both chi-square statistics
 *     close to the MES);
 *  3. the same MES made by one huge event plus noise-level events fails (RS / chi-square);
 *  4. fewer than three nonzero SES: stage 0, no candidate.
 * Build and run: make test-tpsveto */
#include "../../src/tpsveto.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int fails = 0;
#define CHECK(c, ...) do { if (!(c)) { fails++; printf("FAIL %s:%d: ", __FILE__, __LINE__); printf(__VA_ARGS__); printf("\n"); } } while (0)

static uint64_t s_ = 88172645463325252ULL;
static double urand(void) { s_ ^= s_ << 13; s_ ^= s_ >> 7; s_ ^= s_ << 17; return ((s_ >> 11) + 0.5) / 9007199254740992.0; }
static double nrand(void) { return sqrt(-2 * log(urand())) * cos(2 * M_PI * urand()); }

enum { NQ = 3, QL = 3000, GAP = 40 };

typedef struct { int n, *lab; double *flux; unsigned char *out; wh_layout lay; wh_ctx *ctx; } star_t;

static void make_star(star_t *S, double sigma) {
  S->n = NQ * QL + (NQ - 1) * GAP;
  S->lab = calloc(S->n, sizeof(int)); S->flux = calloc(S->n, sizeof(double)); S->out = calloc(S->n, 1);
  for (int i = 0; i < S->n; i++) {
    int q = i / (QL + GAP), r = i % (QL + GAP);
    S->lab[i] = r < QL ? q + 1 : -1;
    S->flux[i] = r < QL ? sigma * nrand() : 0.0;
  }
  wh_layout_init(&S->lay, S->lab, S->n);
  S->ctx = wh_ctx_new(S->lay.F, wh_daub12, WH_FILTER_LEN);
}

/* box dips of depth d and width w cadences at cadences c0 + j*P (all j inside quarters); amp[j] scales event j */
static void add_dips(star_t *S, double c0, double P, int w, double d, const double *amp, int namp) {
  int j = 0;
  for (double c = c0; c < S->n; c += P, j++) {
    double a = (amp && j < namp) ? amp[j] : 1.0;
    for (int i = (int)c; i < (int)c + w && i < S->n; i++) if (S->lab[i] != -1) S->flux[i] -= a * d;
  }
}

/* whiten for one duration, build the de-emphasized fold inputs, and evaluate at (P, epoch cadence) */
static int eval_at(star_t *S, double dur_h, double c0, double P, tv_result *r, double *mes_out) {
  const double cph = 60 / 29.4243814;
  wh_star st;
  if (wh_star_init(&st, S->ctx, S->flux, S->lab, S->n, S->out, NULL, 0)) return -1;
  int width = wh_pulse_width(cph, dur_h), nb = wh_ctx_nbands(S->ctx);
  double *w = malloc((size_t)S->lay.F * nb * S->lay.nq * sizeof(double));
  double *ch = malloc(3 * (size_t)S->n * sizeof(double)), *nh = malloc(3 * (size_t)S->n * sizeof(double));
  float *cf = malloc(3 * (size_t)S->n * sizeof(float)), *nf = malloc(3 * (size_t)S->n * sizeof(float));
  double *wc = malloc((size_t)S->n * sizeof(double));
  if (wh_whitening_coefficients(&st, wh_variance_window(width, 7), w) || wh_hires(&st, w, width, ch, nh)) return -1;
  for (int i = 0; i < S->n; i++) {
    wc[i] = S->lab[i] == -1 ? 0.0 : 1.0;
    for (int j = 0; j < 3; j++) { size_t k = 3 * (size_t)i + j; cf[k] = (float)(ch[k] * wc[i]); nf[k] = wc[i] == 0 ? 0.0f : (float)(nh[k] * nh[k]); }
  }
  /* best lag within one cadence of the transit centre (pulse centre convention: shift = width/2 + 1) */
  double pc = P * 3, lag0 = (c0 + width / 2.0 - 0.5) * 3, bm = -1; kf_q bl = 0;
  int32_t cap = (int32_t)(3.0 * S->n / pc) + 3, *ix = malloc(cap * 4); float *se = malloc(cap * 4);
  for (int d = -6; d <= 6; d++) {
    double m; if (kf_find_ses(cf, nf, 3 * S->n, kf_to_q(pc), kf_to_q(lag0 + d), ix, se, cap, &m) >= 0 && m > bm) { bm = m; bl = kf_to_q(lag0 + d); }
  }
  tv_star T; memset(&T, 0, sizeof T);
  T.ctx = S->ctx; T.lab = S->lab; T.n = S->n; T.flux = S->flux; T.out = S->out; T.ofill = NULL; T.nf = 0;
  tv_default_gf_params(&T.gfp); T.cph = cph; T.var_win_x = 7; T.rs_thr = 6.8; T.chi2_thr = 7.0; T.gof_thr = 6.8; T.minses = 3; T.seed = 1;
  int rc = tv_evaluate(&T, dur_h, wc, cf, nf, 3 * S->n, kf_to_q(pc), bl, bm, r);
  *mes_out = bm;
  free(w); free(ch); free(nh); free(cf); free(nf); free(wc); free(ix); free(se);
  wh_star_free(&st);
  return rc;
}

int main(void) {
  /* 1. per-quarter whitening equals the whole-star whitened flux */
  {
    star_t S; make_star(&S, 1e-4);
    wh_star st; int ok = !wh_star_init(&st, S.ctx, S.flux, S.lab, S.n, S.out, NULL, 0);
    CHECK(ok, "wh_star_init");
    int nb = wh_ctx_nbands(S.ctx);
    double *w = malloc((size_t)S.lay.F * nb * S.lay.nq * sizeof(double)), *wf = malloc(S.n * sizeof(double));
    double *in = malloc(S.lay.F * sizeof(double)), *o = malloc(S.lay.F * sizeof(double));
    CHECK(!wh_whitening_coefficients(&st, 56, w) && !wh_whitened_flux(&st, w, wf), "whitening");
    long ndiff = 0;
    for (int q = 0; q < S.lay.nq; q++) {
      const int *ix = S.lay.idx + S.lay.off[q];
      for (int i = 0; i < S.lay.len[q]; i++) in[i] = S.flux[ix[i]];
      CHECK(!wh_whiten_quarter(&st, w, q, in, 0, o), "wh_whiten_quarter");
      for (int i = 0; i < S.lay.len[q]; i++) ndiff += memcmp(&o[i], &wf[ix[i]], sizeof(double)) != 0;
    }
    CHECK(ndiff == 0, "wh_whiten_quarter differs from wh_whitened_flux at %ld cadences", ndiff);
    free(w); free(wf); free(in); free(o); wh_star_free(&st);
  }
  /* 2. periodic transits pass */
  {
    star_t S; make_star(&S, 1e-4);
    add_dips(&S, 137, 211.3, 6, 8e-5, NULL, 0);    /* ~43 transits, 3 h */
    tv_result r; double mes;
    CHECK(!eval_at(&S, 3.0, 137, 211.3, &r, &mes), "eval");
    printf("periodic: mes %.2f ntr %d stage %d rs %.2f chi2 %.2f gof %.2f pass %d\n", mes, r.ntr, r.stage, r.rs, r.chi2stat, r.gofstat, r.pass);
    CHECK(mes > 9, "MES %.2f", mes);
    CHECK(r.stage == 3 && r.pass, "a clean periodic signal must pass (stage %d)", r.stage);
    CHECK(r.rs > 0.7 * mes && r.chi2stat > 0.7 * mes, "RS %.2f / chi2 %.2f far below MES %.2f", r.rs, r.chi2stat, mes);
  }
  /* 3. one dominant event (plus weak ones at the same period) fails */
  {
    star_t S; make_star(&S, 1e-4);
    double amp[64]; for (int j = 0; j < 64; j++) amp[j] = 0.0; amp[7] = 1.0;
    add_dips(&S, 137, 211.3, 6, 4.0e-3, amp, 64);   /* one event of SES ~ 70 (MES ~ 8 over 43 positions) */
    tv_result r; double mes;
    CHECK(!eval_at(&S, 3.0, 137, 211.3, &r, &mes), "eval");
    printf("single event: mes %.2f ntr %d stage %d rs %.2f chi2 %.2f gof %.2f max_ses %.1f pass %d\n", mes, r.ntr, r.stage, r.rs, r.chi2stat, r.gofstat, r.max_ses, r.pass);
    CHECK(mes > 7.1, "MES %.2f", mes);
    CHECK(!r.pass, "a single dominant event must be vetoed");
  }
  /* 4. fewer than minSes nonzero SES */
  {
    star_t S; make_star(&S, 1e-4);
    add_dips(&S, 500, 4000, 6, 5e-4, NULL, 0);       /* 3 positions, one in a gap or not: P too long for 3 events in quarters */
    tv_result r; double mes;
    int rc = eval_at(&S, 3.0, 500, 6000, &r, &mes);  /* 2 positions in the data */
    CHECK(rc == 0 && r.stage == 0 && !r.pass, "two events: stage %d pass %d", r.stage, r.pass);
  }
  printf(fails ? "test_tpsveto: %d FAILED\n" : "test_tpsveto: all passed\n", fails);
  return fails != 0;
}
