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
 * Output lines: fold / peak / best as tools/fold_star.cu (first pass), then
 *   tce <kic> <pass> <dur_h> <mes> <period_d> <epoch_mjd> <n_events> <max_ses> <mes_without_max_event>
 *       det <0|1> mes_unmasked <x> events_unmasked <k> masked_frac <x>
 *     strongest detection of each search pass
 *     (after each pass with MES >= threshold, that signal's transits are zero-weighted; KR_PASSES, default 6)
 *   star <kic> <status> whiten_s <s> fold_s <s> max_dropout_stat <x> max_flare_stat <x> invalid_durations <k>
 *     nonfinite_stats <k>; status ok | fold-input | no-valid-durations | dropout-check (NASA's dropout path
 *     needed) | unsupported-zero-crossing. Only "ok" results are final.
 * peak lines: up to 5 local maxima per duration with MES >= KR_PEAK_MIN (default: the threshold).
 * ses lines (KR_SES_PEAKS=N only): the N strongest single events per duration, see below.
 * injmes lines (KR_INJ_FILE=<table>.inject only, injection runs): for each "inj kic P t0 depth dur [mes]"
 *   line j of that file, with the injected signal in <table>.inject.sig<j>.f64 (tools/export_tps.py):
 *   injmes <kic> <j> <P> <t0> <dur_h> exp <E> exp_dur <d> meas <M> meas_dur <d>
 *     E: MES of the injected signal alone through this star's whitening coefficients, TPS pulses and
 *        de-emphasis (the noiseless expectation, the completeness label); M: MES measured on the unmasked
 *        fold inputs at the injected period and epoch; each the maximum over trial durations and lags
 *        within one cadence of the injected epoch. E is nan when the signal file is missing or unusable. */
#include "../src/kfold.h"
#include "../src/whiten.h"
#ifndef FOLD_CPU
#include "../src/kfold_cuda.h"
#endif
#ifdef KR_TPSVETO
#include "../src/tpsveto.h"
#endif
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <sys/file.h>
#include <errno.h>
#include <fcntl.h>
#include <unistd.h>
#include <time.h>

/* Checked allocation: out of memory ends the star with a clear message and exit 3 (the per-star script
   records a failure) instead of a crash or a truncated output file. */
static void *xmalloc(size_t b) { void *p = malloc(b ? b : 1); if (!p) { fprintf(stderr, "kr_search: out of memory (%zu bytes)\n", b); exit(3); } return p; }
static void *xcalloc(size_t n, size_t b) { void *p = calloc(n ? n : 1, b ? b : 1); if (!p) { fprintf(stderr, "kr_search: out of memory (%zu x %zu bytes)\n", n, b); exit(3); } return p; }
/* any finite sample in sv[lo..hi] below thr (a valley between two SES peaks) */
static int ses_valley(const double *sv, long lo, long hi, double thr) {
  for (long i = lo; i <= hi; i++) if (!isnan(sv[i]) && sv[i] < thr) return 1;
  return 0;
}
static double now_s(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }

static double *read_f64(const char *dir, const char *name, long *n) {
  char p[1024];
  snprintf(p, sizeof p, "%s/%s", dir, name);
  FILE *f = fopen(p, "rb");
  if (!f) { fprintf(stderr, "missing %s\n", p); exit(2); }
  fseek(f, 0, SEEK_END); long b = ftell(f); rewind(f);
  *n = b / 8;
  double *x = (double *)xmalloc((size_t)(*n > 0 ? *n : 1) * sizeof(double));
  if (*n && fread(x, 8, *n, f) != (size_t)*n) { fprintf(stderr, "short read %s\n", p); exit(2); }
  fclose(f);
  return x;
}

/* compute_search_periods.m with DR25 parameters (as tools/bench_gpu.cu; validated in gate 3a) */
static double *grid(double dur_h, double cph, double cpd, int32_t sr, double rho, int32_t n_lc, int32_t n_sr,
                    double *step, int32_t *np) {
  const double dur_cad = dur_h * cph * sr;
  /* KR_MIN_PERIOD (days, default 0.5 = DR25): stretch goal 4, ultra-short periods. The duty-cycle limit
     (duration <= 16% of the period) still applies, so short periods need short durations (KR_DURATIONS). */
  /* KR_MAX_PERIOD (days, default none) and KR_DUTY_MAX (default 0.16 = DR25) are for a cheap separate
     ultra-short-period pass only (Kitty task 15): cap the grid at a few days and let durations up to
     KR_DUTY_MAX of the period through, since real USP transits reach ~30% of the period. */
  static double minp_d = -1, maxp_d = 0, duty = 0.16;
  if (minp_d < 0) {
    const char *e = getenv("KR_MIN_PERIOD"); minp_d = e ? atof(e) : 0.5; if (!(minp_d > 0.05)) minp_d = 0.5;
    const char *x = getenv("KR_MAX_PERIOD");
    if (x && *x) { maxp_d = atof(x); if (!(maxp_d > minp_d)) { fprintf(stderr, "kr_search: ignoring KR_MAX_PERIOD '%s'\n", x); maxp_d = 0; } }
    const char *y = getenv("KR_DUTY_MAX");
    if (y && *y) { duty = atof(y); if (!(duty >= 0.01 && duty <= 0.5)) { fprintf(stderr, "kr_search: ignoring KR_DUTY_MAX '%s'\n", y); duty = 0.16; } }
  }
  double minP = fmax((dur_h / 24.0) / duty, minp_d) * cpd * sr;
  double maxP_d = fmin(pow((dur_h / 24.0) / 0.01696, 3), (ceil(n_lc / 2.0) - 1.0) / cpd);
  if (maxp_d > 0) maxP_d = fmin(maxP_d, maxp_d);
  double maxP = maxP_d * cpd * sr;
  double maxSep = 4.0 * (1.0 - rho) * dur_cad;
  *step = fmin((1.0 - rho) * dur_cad, 1.0);
  int32_t cap = 1 << 21, k = 0;
  double *p = (double *)xmalloc(cap * sizeof(double));
  for (double P = minP; P <= maxP && k < cap;) {
    p[k++] = P;
    double nT = ceil((double)n_sr / P), dP = fmin(maxSep / nT, 1.0);
    if (dP == 1.0 && P < ceil(P)) P = ceil(P); else P += dP;
  }
  *np = k;
  if (k == cap) { free(p); *np = -1; return NULL; }   /* grid longer than the cap: refuse, never truncate */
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
  double *early = (double *)xmalloc((size_t)(m > 0 ? m : 1) * sizeof(double));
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


/* initialize_deemphasis_weights + populate_deemphasis_weight: final low-res parameter dp[n] */
static void deemphasis(double *dp, int n, const double *gap, long ngap, const double *fill, long nfill,
                       const double *outl, long nout, const double *pos, long npos, const double *disc, long ndisc,
                       int disc_rows, double tweakK, double longK, double maxShortGap) {
  /* collect_cadences_to_deemphasize: dp(unique(all filled)) = 0, then min with the discontinuity ramps */
  const double *srcs[4] = {gap, fill, outl, pos};
  long ns[4] = {ngap, nfill, nout, npos};
  for (int k = 0; k < 4; k++) for (long i = 0; i < ns[k]; i++) { long c = (long)srcs[k][i]; if (c >= 1 && c <= n) dp[c - 1] = 0; }
  double *tmp = (double *)xmalloc((size_t)n * sizeof(double));
  if (ndisc > 0) {
    /* set_deemphasis_parameter([d d], ...): one row per discontinuity when d is a column; a row
       vector d makes the single row [d(1) d(2)] (NASA's code, reproduced) */
    int nr = disc_rows ? (int)ndisc : 1;
    int *a = (int *)xmalloc(nr * sizeof(int)), *b = (int *)xmalloc(nr * sizeof(int));
    for (int r = 0; r < nr; r++) {
      if (disc_rows) { a[r] = (int)disc[r]; b[r] = (int)disc[r]; }
      else { a[r] = (int)disc[0]; b[r] = (int)(ndisc > 1 ? disc[1] : disc[0]); }
    }
    set_deemphasis_parameter(a, b, nr, tweakK, n, tmp);
    for (int i = 0; i < n; i++) if (tmp[i] < dp[i] || isnan(dp[i])) dp[i] = tmp[i];
    free(a); free(b);
  } else {
    /* no discontinuities: set_deemphasis_parameter returns ones, and min(NaN, 1) is 1 in Octave */
    for (int i = 0; i < n; i++) if (isnan(dp[i]) || dp[i] > 1) dp[i] = 1;
  }
  /* update_deemphasis_parameter_for_long_gaps */
  int *gs = (int *)xmalloc((size_t)n * sizeof(int)), *ge = (int *)xmalloc((size_t)n * sizeof(int)), ng = 0;
  for (int i = 0; i < n;) {
    if (dp[i] != 0) { i++; continue; }
    int j = i;
    while (j + 1 < n && dp[j + 1] == 0) j++;
    if (j - i + 1 > maxShortGap) { gs[ng] = i + 1; ge[ng] = j + 1; ng++; }
    i = j + 1;
  }
  if (ng > 0) {
    int Kl = (int)longK;
    double *dummy = (double *)xmalloc((size_t)(Kl + 2) * sizeof(double));
    int da = Kl + 1, db = Kl + 2;
    set_deemphasis_parameter(&da, &db, 1, longK, Kl + 2, dummy);
    double mn = INFINITY;
    for (int i = 0; i < Kl + 2; i++) if (dummy[i] != 0 && dummy[i] < mn) mn = dummy[i];
    free(dummy);
    int *ka = (int *)xmalloc(ng * sizeof(int)), *kb = (int *)xmalloc(ng * sizeof(int)), nk = 0;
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

/* Zero the fold inputs, in every duration, of all samples whose pulse centre lies strictly inside
   (1.5 D + d)/2 of a transit centre of a detection (duration D at index kd, origin orig[kd], period pc
   and lag in kd's samples). */
static void mask_detection(float **cfs, float **nfs, long ndur, const double *durs, const double *orig,
                           double cph, double cpd, int sr, long nsr, double pc, double lag, long kd, double dd) {
  for (long k = 0; k < ndur; k++) {
    if (!cfs[k]) continue;
    double half = 0.5 * (1.5 * dd + durs[k]) * cph * sr;
    double c0 = lag + (orig[kd] - orig[k]) * cpd * sr;
    while (c0 - pc + half > 0) c0 -= pc;
    for (double c = c0; c < nsr + half; c += pc) {
      long a = (long)floor(c - half) + 1, b = (long)ceil(c + half) - 1;
      if (a < 0) a = 0;
      if (b > nsr - 1) b = nsr - 1;
      for (long i = a; i <= b; i++) { cfs[k][i] = 0.0f; nfs[k][i] = 0.0f; }
    }
  }
}

/* KR_REWHITEN: replace a detection's in-transit cadences (+-0.75 D + 1 cadence around each transit) in
   the flux by a straight line between the medians of the unreplaced cadences of the same quarter just
   before and after (max(D, 6 cadences) each side), so that the next pass's whitening no longer sees
   the removed planet. Returns the number of cadences replaced. */
static long remove_transits(double *flux, unsigned char *repl, const int *lab, long n, double t0, double cpd,
                            double cph, double period_d, double epoch_mjd, double dur_h, double *buf) {
  double hw = 0.75 * dur_h * cph + 1.0;
  long refw = (long)lround(dur_h * cph); if (refw < 6) refw = 6;
  long nrep = 0;
  double c = (epoch_mjd - t0) * cpd, pcad = period_d * cpd;
  while (c - pcad + hw >= 0) c -= pcad;
  for (; c - hw < n; c += pcad) {
    long a = (long)ceil(c - hw), b = (long)floor(c + hw);
    if (a < 0) a = 0;
    if (b > n - 1) b = n - 1;
    if (a > b) continue;
    int q = lab[(a + b) / 2];
    double y[2] = {NAN, NAN}, x[2] = {0, 0};
    for (int side = 0; side < 2; side++) {
      long m = 0; double xs = 0;
      for (long j = 1; j <= 4 * refw && m < refw; j++) {
        long i = side == 0 ? a - j : b + j;
        if (i < 0 || i >= n) break;
        if (lab[i] != q || repl[i] || isnan(flux[i])) continue;
        buf[m++] = flux[i]; xs += i;
      }
      if (m == 0) continue;
      for (long u = 1; u < m; u++) { double v = buf[u]; long w2 = u - 1; while (w2 >= 0 && buf[w2] > v) { buf[w2 + 1] = buf[w2]; w2--; } buf[w2 + 1] = v; }
      y[side] = m % 2 ? buf[m / 2] : 0.5 * (buf[m / 2 - 1] + buf[m / 2]);
      x[side] = xs / m;
    }
    if (isnan(y[0]) && isnan(y[1])) continue;
    if (isnan(y[0])) { y[0] = y[1]; x[0] = x[1] - 1; }
    if (isnan(y[1])) { y[1] = y[0]; x[1] = x[0] + 1; }
    for (long i = a; i <= b; i++) {
      if (lab[i] != q) continue;
      double f = (i - x[0]) / (x[1] - x[0]);
      flux[i] = y[0] + f * (y[1] - y[0]);
      if (!repl[i]) { repl[i] = 1; nrep++; }
    }
  }
  return nrep;
}

/* GPU slots: with KR_GPU_LOCK_DIR set, hold one of KR_GPU_SLOTS (default 2) lock files while folding,
   so that only that many processes use the GPU (and hold a CUDA context) at a time. Returns the
   locked fd, or -1 when no locking is asked for; *wait_s gets the time spent waiting.
   Several GPUs (KR_NGPUS = G > 1, default 1): G x KR_GPU_SLOTS slots, and the process holding slot i folds on
   GPU i mod G (CUDA_VISIBLE_DEVICES set before the first CUDA call; an existing CUDA_VISIBLE_DEVICES list is
   indexed into). With KR_NGPUS unset the slots and the device are exactly as before. */
/* KR_NGPUS: unset -> 1; otherwise must be a whole positive integer (a typo must not silently mean one GPU) */
static int kr_ngpus(void) {
  const char *e = getenv("KR_NGPUS"); if (!e || !*e) return 1;
  char *end; errno = 0; long v = strtol(e, &end, 10);
  if (errno || *end || v < 1 || v > 64) { fprintf(stderr, "KR_NGPUS='%s' is not an integer in 1..64\n", e); exit(2); }
  return (int)v;
}
static void gpu_pick_device(int slot) {
  int g = kr_ngpus();
  if (g <= 1) return;
  int k = slot % g;
  const char *vis = getenv("CUDA_VISIBLE_DEVICES");
  char buf[64];
  if (vis && *vis) {                                   /* pick the k-th entry of the existing list */
    const char *q = vis;
    for (int j = 0; j < k && q; j++) { q = strchr(q, ','); if (q) q++; }
    if (!q) { fprintf(stderr, "KR_NGPUS=%d but CUDA_VISIBLE_DEVICES=%s has fewer entries\n", g, vis); exit(2); }
    size_t len = strcspn(q, ","); if (len >= sizeof buf) len = sizeof buf - 1;
    memcpy(buf, q, len); buf[len] = 0;
  } else snprintf(buf, sizeof buf, "%d", k);
  setenv("CUDA_VISIBLE_DEVICES", buf, 1);
}

static int gpu_slot_acquire(double *wait_s) {
  const char *dir = getenv("KR_GPU_LOCK_DIR");
  *wait_s = 0;
  /* No lock directory set: still serialize the processes on this machine (default /tmp/kr_gpulock);
     KR_GPU_LOCK_DIR=none turns locking off (single-process use). */
  static char defdir[64];
  if (!dir || !*dir) {   /* per-user default, private to this user */
    snprintf(defdir, sizeof defdir, "/tmp/kr-gpu-%u", (unsigned)getuid());
    if (mkdir(defdir, 0700) && errno != EEXIST) { perror(defdir); exit(2); }
    struct stat st;
    if (lstat(defdir, &st) || !S_ISDIR(st.st_mode) || st.st_uid != getuid()) {
      fprintf(stderr, "%s: not a directory owned by this user\n", defdir); exit(2);
    }
    dir = defdir;
  }
  if (!strcmp(dir, "none")) { gpu_pick_device(0); return -1; }
  int n = getenv("KR_GPU_SLOTS") ? atoi(getenv("KR_GPU_SLOTS")) : 2;
  if (n < 1) n = 1;
  int ng = kr_ngpus();
  if (ng > 1) n *= ng;
  double t0 = now_s();
  char p[1024];
  for (;;) {
    for (int i = 0; i < n; i++) {
      snprintf(p, sizeof p, "%s/gpu%d.lock", dir, i);
      int fd = open(p, O_RDWR | O_CREAT | O_NOFOLLOW, 0600);
      if (fd < 0) { perror(p); exit(2); }                      /* missing or unwritable lock directory */
      if (flock(fd, LOCK_EX | LOCK_NB) == 0) { *wait_s = now_s() - t0; gpu_pick_device(i); return fd; }
      int e = errno; close(fd);
      if (e != EWOULDBLOCK && e != EAGAIN) { errno = e; perror(p); exit(2); }
    }
    usleep(200000);
  }
}

/* KR_INJ_FILE: injections of this star ("inj kic P t0 depth dur [mes]" lines) and their signals */
typedef struct { double P, t0, dur; int have_sig; wh_star st; float **cs; } inj_t;

static int read_injections(const char *file, long n, const int *lab, const wh_ctx *ctx, inj_t **out) {
  FILE *f = fopen(file, "r");
  if (!f) { fprintf(stderr, "kr_search: KR_INJ_FILE %s: %s\n", file, strerror(errno)); return 0; }
  char line[512]; int m = 0, cap = 8;
  inj_t *v = (inj_t *)xcalloc((size_t)cap, sizeof(inj_t));
  unsigned char *zero = (unsigned char *)xcalloc((size_t)n, 1);
  while (fgets(line, sizeof line, f)) {
    long k; double P, t0, dep, dur;
    if (sscanf(line, "inj %ld %lf %lf %lf %lf", &k, &P, &t0, &dep, &dur) != 5) continue;
    if (!(P > 0 && dur > 0 && isfinite(t0))) continue;
    if (m == cap) { cap *= 2; v = (inj_t *)realloc(v, (size_t)cap * sizeof(inj_t)); if (!v) { fprintf(stderr, "kr_search: out of memory\n"); exit(3); } }
    inj_t *q = &v[m]; memset(q, 0, sizeof *q);
    q->P = P; q->t0 = t0; q->dur = dur;
    char p[1100]; snprintf(p, sizeof p, "%s.sig%d.f64", file, m);
    FILE *g = fopen(p, "rb");
    if (g) {
      double *x = (double *)xmalloc((size_t)n * sizeof(double));
      fseek(g, 0, SEEK_END); long b = ftell(g); rewind(g);
      int ok = b == 8 * n && fread(x, 8, (size_t)n, g) == (size_t)n;
      for (long i = 0; ok && i < n; i++) ok = isfinite(x[i]);
      if (ok && wh_star_init(&q->st, ctx, x, lab, (int)n, zero, NULL, 0) == 0) q->have_sig = 1;
      else fprintf(stderr, "kr_search: injection signal %s unusable (size %ld, %ld cadences)\n", p, b, n);
      free(x); fclose(g);
    } else fprintf(stderr, "kr_search: no injection signal %s\n", p);
    m++;
  }
  fclose(f); free(zero);
  *out = v;
  return m;
}

/* max over lags within +-3 samples (one cadence) of the injected epoch of kf_find_ses' MES */
static double mes_at(const float *c, const float *nn, long nsr, double cpd, int sr, double orig_k, double P, double t0) {
  double ps = P * cpd * sr, c0 = (t0 - orig_k) * cpd * sr, best = -INFINITY;
  if (!(ps >= 1)) return NAN;
  double lag0 = fmod(c0, ps); if (lag0 < 0) lag0 += ps;
  int32_t cap = (int32_t)(nsr / ps) + 3;
  int32_t *ix = (int32_t *)xmalloc((size_t)cap * sizeof(int32_t)); float *se = (float *)xmalloc((size_t)cap * sizeof(float));
  for (int d = -3; d <= 3; d++) {
    double l = fmod(lag0 + d, ps); if (l < 0) l += ps;
    double m = NAN;
    if (kf_find_ses(c, nn, (int32_t)nsr, kf_to_q(ps), kf_to_q(l), ix, se, cap, &m) >= 0 && isfinite(m) && m > best) best = m;
  }
  free(ix); free(se);
  return isfinite(best) ? best : NAN;
}

#ifdef KR_TPSVETO
/* ---------------------------------------------------------------- NASA TPS veto loop (KR_TPS_VETO=1)
   Port of fold_statistics_and_apply_vetoes.m / search_for_valid_detections and
   locate_strongest_statistics.m (DR25: maxRemovedFeatureCount 2, maxFoldingLoopCount 1000); the per-
   detection vetoes are src/tpsveto.c. Off by default: without KR_TPS_VETO the search is unchanged. */

/* determine_range_of_asymmetric_peak (1-based MATLAB indices returned 0-based) */
static void asym_range(const float *v, long n, double limit, long *lo, long *hi) {
  double mn = INFINITY; int any = 0;
  for (long i = 0; i < n; i++) if (v[i] > 0) { any = 1; if (v[i] < mn) mn = v[i]; }
  if (!any) mn = 0;
  long mi = 0; double mv = -INFINITY;
  for (long i = 0; i < n; i++) { double x = (double)v[i] - mn; if (x >= mv) { mv = x; mi = i; } }   /* find_last_max_value */
  double half = mv / 2;
  long f = -1;   /* find(v(maxIndex:end) < half, 1) - 1: offset of the first sample below half the peak */
  for (long i = mi; i < n; i++) if ((double)v[i] - mn < half) { f = i - mi; break; }
  if (f >= 0) { if (f > limit) f = (long)limit; f = f + mi; }
  else f = mi;
  long b = -1;
  for (long i = mi; i >= 0; i--) if ((double)v[i] - mn < half) { b = i; break; }
  if (b >= 0) { if (b < mi - limit) b = (long)(mi - limit); }
  else b = mi;
  *lo = b; *hi = f;
}
/* index of the strongest value (MATLAB max: first) -- stand-in for locate_center_of_asymmetric_peak */
/* largest SES of a fold (find_index_of_ses_added_to_yield_mes + max) and its 0-based super-resolution index */
static int max_ses_of(const float *cf, const float *nf, long nsr, kf_q pq, kf_q lq, double *ms, int32_t *mi) {
  int64_t cap = (int64_t)((double)nsr / kf_from_q(pq)) + 3; double m = 0;
  int32_t *ix = (int32_t *)xmalloc((size_t)cap * 4); float *se = (float *)xmalloc((size_t)cap * 4);
  int64_t ne = kf_find_ses(cf, nf, (int32_t)nsr, pq, lq, ix, se, cap, &m);
  *ms = -INFINITY; *mi = -1;
  for (int64_t j = 0; j < ne; j++) if (se[j] > *ms) { *ms = se[j]; *mi = ix[j]; }
  free(ix); free(se);
  return ne < 0 ? -1 : 0;
}
static long argmax_f(const float *v, long n) { long b = 0; for (long i = 1; i < n; i++) if (v[i] > v[b]) b = i; return b; }

typedef struct { double mes; kf_q pq, lq; } vcand;
static int vcand_cmp(const void *a, const void *b) {
  double x = ((const vcand *)a)->mes, y = ((const vcand *)b)->mes; return (x < y) - (x > y);   /* descending */
}

/* locate_strongest_statistics on one duration's fold (per-period max MES mx[]), phases by kf_fold_phases */
static int vlocate(const float *cf, const float *nf, long nsr, const double *per, int32_t np, const float *mx_in,
                   double step, int minses, int maxloop, double thr, double tlen_sr, vcand **out) {
  float *fs = (float *)xmalloc((size_t)np * sizeof(float)); memcpy(fs, mx_in, (size_t)np * sizeof(float));
  long cap = 64, nl = 0; vcand *L = (vcand *)xmalloc((size_t)cap * sizeof(vcand));
  int stillP = 1, nP = 0, above = 1; double minlatch = thr;
  long pcap = 0; float *pm = NULL; kf_q *plg = NULL;
  while (stillP && nP < maxloop) {
    long ib = argmax_f(fs, np); double best = fs[ib];
    if (nP == 0 && best < minlatch) above = 0;
    if (best < minlatch && above) break;
    double P = per[ib]; nP++;
    int64_t nph = kf_num_phases(kf_to_q(P), kf_to_q(step));
    if (nph > pcap) { pcap = nph; free(pm); free(plg); pm = (float *)xmalloc((size_t)pcap * 4); plg = (kf_q *)xmalloc((size_t)pcap * 8); }
    int64_t got = kf_fold_phases(cf, nf, (int32_t)nsr, kf_to_q(P), kf_to_q(step), minses, pm, plg, pcap);
    if (got < 0) got = 0;
    double maxlag = (double)nsr - (minses - 1) * P - 1;
    long last = -1;
    for (long i = 0; i < got; i++) if (kf_from_q(plg[i]) <= maxlag) last = i;
    long nphs = last + 1;
    for (long i = 0; i < nphs; i++) if (isnan(pm[i])) pm[i] = 0;
    int nPh = 0;
    while (nphs > 0 && nPh < maxloop) {
      long jb = argmax_f(pm, nphs); double bm = pm[jb];
      if (bm < minlatch && nPh > 0) break;
      nPh++;
      if (nl == cap) { cap *= 2; L = (vcand *)realloc(L, (size_t)cap * sizeof(vcand)); if (!L) { fprintf(stderr, "kr_search: out of memory\n"); exit(3); } }
      L[nl].mes = bm; L[nl].pq = kf_to_q(P); L[nl].lq = plg[jb]; nl++;
      if (nl % maxloop == 0) {
        vcand *tmp = (vcand *)xmalloc((size_t)nl * sizeof(vcand)); memcpy(tmp, L, (size_t)nl * sizeof(vcand));
        qsort(tmp, (size_t)nl, sizeof(vcand), vcand_cmp); minlatch = tmp[maxloop - 1].mes; free(tmp);
      }
      double bl = kf_from_q(plg[jb]); long ed = 0; double bd = INFINITY;
      for (long i = 0; i < nphs; i++) { double d = fabs(kf_from_q(plg[i]) - (bl + tlen_sr)); if (d < bd) { bd = d; ed = i; } }
      long lo, hi; asym_range(pm, nphs, (double)(ed - jb), &lo, &hi);
      for (long i = lo; i <= hi; i++) pm[i] = 0;
      if (!above) break;
    }
    if (!above) break;
    long ed = 0; double bd = INFINITY;
    for (long i = 0; i < np; i++) { double d = fabs(per[i] - (P + tlen_sr)); if (d < bd) { bd = d; ed = i; } }
    long lo, hi; asym_range(fs, np, (double)(ed - ib), &lo, &hi);
    for (long i = lo; i <= hi; i++) fs[i] = 0;
  }
  free(fs); free(pm); free(plg);
  long nint = 0;
  qsort(L, (size_t)nl, sizeof(vcand), vcand_cmp);
  for (long i = 0; i < nl; i++) nint += L[i].mes >= thr;
  if (nint < 1) nint = 1;
  if (nint > maxloop) nint = maxloop;
  if (nint > nl) nint = nl;
  *out = L;
  return (int)nint;
}

typedef struct {
  int cand, nev, nrem, exitc;        /* exitc: 0 done, 1 loop-count limit, 2 time limit */
  double mes; kf_q pq, lq;
  tv_result tv;
} vres;

/* fold one duration over its period grid (the same call as the search passes) */
static int vfold(float *cf, float *nf, long nsr, const kf_q *pq, int32_t np, double step, int minses, float *mx, kf_q *lx, float *mn) {
  double ms = 0; (void)ms;
#ifdef FOLD_CPU
  return kf_fold_periods(cf, nf, (int32_t)nsr, pq, np, kf_to_q(step), minses, mx, lx, mn, NULL, NULL, NULL, NULL, NULL);
#else
  return !(getenv("KR_FOLD_SCREEN") && !atoi(getenv("KR_FOLD_SCREEN")))
    ? kfg_fold_periods_screen(cf, nf, (int32_t)nsr, pq, np, kf_to_q(step), minses, mx, lx, mn, NULL, NULL, NULL, NULL, NULL, &ms)
    : kfg_fold_periods(cf, nf, (int32_t)nsr, pq, np, kf_to_q(step), minses, mx, lx, mn, NULL, NULL, NULL, NULL, NULL, &ms);
#endif
}

/* search_for_valid_detections for one duration. mx/lx: this pass's fold of cf/nf (refolded here after a
   feature removal, which zeroes cf/nf/wc/ses1 in place: the removal persists for later passes). */
static void veto_duration(const tv_star *S, double dur, double cph, double cpd, float *cf, float *nf, double *wc,
                          const double *ses1, long n, long nsr, const double *per, const kf_q *pq, int32_t np,
                          double step, int minses, double thr, const float *mx0, int maxloop, int maxrem,
                          double tmax, vres *R) {
  memset(R, 0, sizeof *R); R->mes = -1;
  float *mx = (float *)xmalloc((size_t)np * 4), *mn = (float *)xmalloc((size_t)np * 4);
  kf_q *lx = (kf_q *)xmalloc((size_t)np * 8);
  memcpy(mx, mx0, (size_t)np * 4);
  double tlen = (double)lround(dur / 24.0 * cpd) * 3, t0 = now_s();
  vcand last = {-1, 0, 0}; tv_result lastv; memset(&lastv, 0, sizeof lastv); lastv.rs = lastv.chi2stat = lastv.gofstat = NAN;
  int complete = 0, removed = 0, it = 0;
  while (!complete) {
    if (it++ > 0 && vfold(cf, nf, nsr, pq, np, step, minses, mx, lx, mn)) { fprintf(stderr, "veto refold failed\n"); break; }
    int nwant = removed < maxrem ? 1 : maxloop;
    vcand *L = NULL;
    int nL = vlocate(cf, nf, nsr, per, np, mx, step, minses, nwant, thr, tlen, &L);
    if (nL < 1) { free(L); break; }
    if (L[0].mes < thr) {   /* nothing above threshold (left): NASA latches this strongest sub-threshold value */
      last = L[nL - 1]; memset(&lastv, 0, sizeof lastv); lastv.rs = lastv.chi2stat = lastv.gofstat = NAN;
      complete = 1; free(L); break;
    }
    int i = 0;
    while (!complete && i < nL) {
      tv_result v;
      if (tv_evaluate(S, dur, wc, cf, nf, nsr, L[i].pq, L[i].lq, L[i].mes, &v)) v.pass = 0;
      R->nev++;
      last = L[i]; lastv = v;
      if (v.pass && L[i].mes >= thr && L[i].mes > R->mes) {
        R->cand = 1; R->mes = L[i].mes; R->pq = L[i].pq; R->lq = L[i].lq; R->tv = v;
        if (i == nL - 1 || R->mes >= L[i + 1].mes) complete = 1;
      }
      i++;
      if (now_s() - t0 > tmax) { complete = 1; R->exitc = 2; }
    }
    if (i >= maxloop) R->exitc = R->exitc ? R->exitc : 1;
    if (!complete && removed < maxrem) {
      /* remove_feature: the strongest SES of the first candidate, if >= thr * sqrt(minSes): de-emphasize the
         cadences around it where the (normal-resolution, unweighted) SES stays >= thr */
      double msv; int32_t msi;
      int ok = max_ses_of(cf, nf, nsr, L[0].pq, L[0].lq, &msv, &msi) == 0;
      int fr = 0;
      if (ok && msi >= 0 && msv >= thr * sqrt((double)minses)) {
        long c1 = lround((double)(msi + 1) / 3.0);   /* round(indexHiRes / 3), 1-based */
        if (c1 < 1) c1 = 1;
        if (c1 > n) c1 = n;
        long a = -1, b = -1;
        for (long t = c1; t >= 1; t--) if (ses1[t - 1] < thr) { a = t; break; }
        if (a < 0) a = 1;
        for (long t = c1 + 1; t <= n; t++) if (ses1[t - 1] < thr) { b = t; break; }
        if (b < 0) b = n;
        for (long t = a; t <= b; t++) { wc[t - 1] = 0; for (int j = 0; j < 3; j++) { cf[3 * (t - 1) + j] = 0; nf[3 * (t - 1) + j] = 0; } }
        fr = 1; removed++; R->nrem++;
      }
      if (!fr) maxrem = removed;
    } else complete = 1;
    free(L);
  }
  if (!R->cand) { R->mes = last.mes; R->pq = last.pq; R->lq = last.lq; R->tv = lastv; }
  free(mx); free(mn); free(lx);
}
#endif

/* KR_DUMP=path|dir (opt-in, for equivalence checks; tools/perf/compare_results.py --dump): the full-precision record of a
   run. Per (pass, duration) fold: FNV-1a 64 hashes of the float32 bits of every period's max MES, min MES and lag
   (quantised), so any single differing result bit changes the line; with KR_DUMP_ARRAYS=1 also every period's raw
   bits ("arr" lines, large). Winner, peaks, tces and best are written with %.9g (float) / %.17g (double): exact. */
static uint64_t dump_fnv(const void *p, size_t nbytes) {
  const unsigned char *b = (const unsigned char *)p; uint64_t h = 1469598103934665603ULL;
  for (size_t i = 0; i < nbytes; i++) { h ^= b[i]; h *= 1099511628211ULL; }
  return h;
}

int main(int argc, char **argv) {
  if (argc < 2) { fprintf(stderr, "usage: %s dumpdir [threshold]\n", argv[0]); return 2; }
  const char *dir = argv[1];
  /* threshold: a finite number > 0 with nothing after it ("garbage" read as 0 by atof would accept every
     peak; "nan" would reject all of them) */
  double thr = 7.1;
  if (argc > 2) {
    char *end = NULL; errno = 0;
    thr = strtod(argv[2], &end);
    if (end == argv[2] || *end != '\0' || errno == ERANGE || !isfinite(thr) || thr <= 0) {
      fprintf(stderr, "kr_search: threshold must be a finite number > 0, got '%s'\n", argv[2]); return 2;
    }
  }
  char path[1024], key[64], line[512];
  snprintf(path, sizeof path, "%s/meta.txt", dir);
  FILE *m = fopen(path, "r");
  if (!m) { perror(path); return 2; }
  long kic = 0; int ncad = 0, sr = 3, minses = 3, disc_r = 0, disc_c = 0, zero_cross = -1;
  double cph = 0, cpd = 0, t0 = 0, t0s = NAN, rho = 0.95, tweak = 12, safemode = 2, maxar = 25, corrx = 5, dthr = 1e6, varx = 7;
  while (fgets(line, sizeof line, m)) {
    if (sscanf(line, "%63s", key) != 1) continue;
    if (!strcmp(key, "kic")) sscanf(line, "%*s %ld", &kic);
    else if (!strcmp(key, "ncad")) sscanf(line, "%*s %d", &ncad);
    else if (!strcmp(key, "sr")) sscanf(line, "%*s %d", &sr);
    else if (!strcmp(key, "cph")) sscanf(line, "%*s %lf", &cph);
    else if (!strcmp(key, "cpd")) sscanf(line, "%*s %lf", &cpd);
    else if (!strcmp(key, "t0mjd")) sscanf(line, "%*s %lf", &t0);
    else if (!strcmp(key, "t0start_mjd")) sscanf(line, "%*s %lf", &t0s);
    else if (!strcmp(key, "minses")) sscanf(line, "%*s %d", &minses);
    else if (!strcmp(key, "rho")) sscanf(line, "%*s %lf", &rho);
    else if (!strcmp(key, "tweak_cad")) sscanf(line, "%*s %lf", &tweak);
    else if (!strcmp(key, "safemode_days")) sscanf(line, "%*s %lf", &safemode);
    else if (!strcmp(key, "max_ar_order")) sscanf(line, "%*s %lf", &maxar);
    else if (!strcmp(key, "max_corr_win_x")) sscanf(line, "%*s %lf", &corrx);
    else if (!strcmp(key, "dropout_thr")) sscanf(line, "%*s %lf", &dthr);
    else if (!strcmp(key, "var_win_x")) sscanf(line, "%*s %lf", &varx);
    else if (!strcmp(key, "disc_shape")) sscanf(line, "%*s %d %d", &disc_r, &disc_c);
    else if (!strcmp(key, "zero_cross")) sscanf(line, "%*s %d", &zero_cross);
  }
  fclose(m);
  if (sr != 3 || !ncad || !cph) { fprintf(stderr, "%ld: unsupported meta\n", kic); return 2; }
  /* reaction-wheel zero-crossing de-weighting (off in DR25) is not ported: refuse rather than ignore it */
  if (zero_cross != 0) { printf("star %ld unsupported-zero-crossing\n", kic); return 3; }
  long n, nl, no, nf, np_, ng, nfi, nou, nd, ndp, ndur;
  double *flux = read_f64(dir, "flux.f64", &n), *qlab = read_f64(dir, "qlabel.f64", &nl);
  double *oind = read_f64(dir, "outind.f64", &no), *ofill = read_f64(dir, "outfill.f64", &nf);
  double *pos = read_f64(dir, "posout.f64", &np_), *gap = read_f64(dir, "gapidx.f64", &ng);
  double *fill = read_f64(dir, "fillidx.f64", &nfi), *outl = read_f64(dir, "outidx.f64", &nou);
  double *disc = read_f64(dir, "discidx.f64", &nd), *dp0 = read_f64(dir, "deemph0.f64", &ndp);
  double *durs = read_f64(dir, "durations.f64", &ndur);
  /* KR_DURATIONS="0.5,0.75,1,...,24" (hours): stretch goal 4, a wider trial-duration grid than DR25's
     1.5-15 h (ultra-short-period planets have sub-hour transits; long-period giants around evolved stars
     last more than 15 h). Replaces the list from the dump. */
  if (getenv("KR_DURATIONS") && *getenv("KR_DURATIONS")) {
    char *buf = strdup(getenv("KR_DURATIONS")), *tok, *sp = NULL; long m = 0;
    double *nd2 = (double *)xmalloc(64 * sizeof(double));
    for (tok = strtok_r(buf, ", ", &sp); tok && m < 64; tok = strtok_r(NULL, ", ", &sp)) {
      double v = atof(tok);
      if (!(v >= 0.25 && v <= 72)) { fprintf(stderr, "kr_search: bad KR_DURATIONS entry '%s'\n", tok); return 2; }
      nd2[m++] = v;
    }
    free(buf);
    if (m == 0) { fprintf(stderr, "kr_search: KR_DURATIONS is empty\n"); return 2; }
    free(durs); durs = nd2; ndur = m;
  }
  if (n != ncad || nl != n || no != n || ndp != n) { fprintf(stderr, "%ld: inconsistent inputs\n", kic); return 2; }
  int *lab = (int *)xmalloc(n * sizeof(int));
  unsigned char *out = (unsigned char *)xmalloc(n);
  for (long i = 0; i < n; i++) { lab[i] = (int)qlab[i]; out[i] = oind[i] != 0; }
  double tw0 = now_s();
  wh_layout lay;
  if (wh_layout_init(&lay, lab, (int)n)) { fprintf(stderr, "%ld: layout failed\n", kic); return 1; }
  wh_ctx *ctx = wh_ctx_new(lay.F, wh_daub12, WH_FILTER_LEN);
  wh_star st;
  if (!ctx || wh_star_init(&st, ctx, flux, lab, (int)n, out, ofill, (int)nf)) { fprintf(stderr, "%ld: whitening init failed\n", kic); return 1; }
  int nb = wh_ctx_nbands(ctx), nq = lay.nq, F = lay.F;
  inj_t *inj = NULL; int ninj = 0;
  if (getenv("KR_INJ_FILE") && *getenv("KR_INJ_FILE")) ninj = read_injections(getenv("KR_INJ_FILE"), n, lab, ctx, &inj);
  for (int j = 0; j < ninj; j++) inj[j].cs = (float **)xcalloc((size_t)ndur, sizeof(float *));
  /* de-emphasis weights (independent of the trial duration with DR25's inputs) */
  double *dp = (double *)xmalloc(n * sizeof(double));
  memcpy(dp, dp0, n * sizeof(double));
  deemphasis(dp, (int)n, gap, ng, fill, nfi, outl, nou, pos, np_, disc, nd, disc_c == 1 || nd <= 1, tweak,
             round(cpd * safemode), corrx * maxar);
  double *wsr_d = (double *)xmalloc((size_t)3 * n * sizeof(double));
  for (long i = 0; i < n; i++) { double w = to_weight(dp[i]); for (int j = 0; j < 3; j++) wsr_d[3 * i + j] = w; }
  /* KR_TPS_VETO=1: NASA's veto loop after each fold (robust statistic, chi-square, removal of dominant
     single events; tools/kr_search.cu veto_duration, src/tpsveto.c). Default off: nothing below changes. */
  int veto = getenv("KR_TPS_VETO") && atoi(getenv("KR_TPS_VETO")) > 0;
  const char *vcheck = getenv("KR_VETO_CHECK"); if (vcheck && !*vcheck) vcheck = NULL;
#ifndef KR_TPSVETO
  if (veto || vcheck) { fprintf(stderr, "kr_search: KR_TPS_VETO=1 but this build has no veto port (build with -DKR_TPSVETO)\n"); return 2; }
#else
  double **vwc = NULL, **vses1 = NULL; tv_star TS; memset(&TS, 0, sizeof TS);
  int vmaxloop = 1000; double vtmax = 1800;
  if (veto || vcheck) {
    if (veto && getenv("KR_REWHITEN") && atoi(getenv("KR_REWHITEN")) > 0) { fprintf(stderr, "kr_search: KR_TPS_VETO with KR_REWHITEN is not supported\n"); return 2; }
    if (getenv("KR_VETO_MAXLOOP")) vmaxloop = atoi(getenv("KR_VETO_MAXLOOP"));
    if (getenv("KR_VETO_MAX_S")) vtmax = atof(getenv("KR_VETO_MAX_S"));
    if (vmaxloop < 1) vmaxloop = 1;
    vwc = (double **)xcalloc((size_t)ndur, sizeof(double *)); vses1 = (double **)xcalloc((size_t)ndur, sizeof(double *));
    TS.ctx = ctx; TS.lab = lab; TS.n = (int)n; TS.flux = flux; TS.out = out; TS.ofill = ofill; TS.nf = (int)nf;
    tv_default_gf_params(&TS.gfp); TS.gfp.maxArOrderLimit = maxar; TS.gfp.maxCorrelationWindowXFactor = corrx;
    TS.cph = cph; TS.var_win_x = varx; TS.minses = minses; TS.seed = 0x5eed0000ULL + (uint64_t)kic;
    TS.force = getenv("KR_VETO_FORCE") && atoi(getenv("KR_VETO_FORCE")) > 0;   /* diagnostics: all statistics, same verdicts */
    TS.rs_thr = getenv("KR_VETO_RS") ? atof(getenv("KR_VETO_RS")) : 6.8;
    TS.chi2_thr = getenv("KR_VETO_CHI2") ? atof(getenv("KR_VETO_CHI2")) : 7.0;
    TS.gof_thr = getenv("KR_VETO_GOF") ? atof(getenv("KR_VETO_GOF")) : 6.8;
  }
#endif
  double *w = (double *)xmalloc((size_t)F * nb * nq * sizeof(double));
  double *ch = (double *)xmalloc((size_t)3 * n * sizeof(double)), *nh = (double *)xmalloc((size_t)3 * n * sizeof(double));
  double *c1 = (double *)xmalloc(n * sizeof(double)), *n1 = (double *)xmalloc(n * sizeof(double));
  double *pulse = (double *)xmalloc(4096 * sizeof(double));
  float *cf = (float *)xmalloc((size_t)3 * n * sizeof(float)), *nf2 = (float *)xmalloc((size_t)3 * n * sizeof(float));
  double maxdrop = 0, maxflare = 0, best_mes = -1, best_p = 0, best_e = 0, best_d = 0, fold_s = 0;
  int status_ok = 1, n_invalid = 0, n_stat_nonfinite = 0, n_valid = 0;
  const char *dumpdir = getenv("KR_DUMP_FOLD");
  FILE *dumpf = NULL; const char *dumppath = getenv("KR_DUMP"); int dump_arrays = getenv("KR_DUMP_ARRAYS") && atoi(getenv("KR_DUMP_ARRAYS")) > 0;
  if (dumppath && *dumppath) {   /* a directory (must exist): DIR/<kic>.dump, so one setting serves a whole run; else the file itself */
    char dp[4096]; struct stat dst;
    if (stat(dumppath, &dst) == 0 && S_ISDIR(dst.st_mode)) snprintf(dp, sizeof dp, "%s/%ld.dump", dumppath, kic); else snprintf(dp, sizeof dp, "%s", dumppath);
    dumpf = fopen(dp, "w"); if (!dumpf) { fprintf(stderr, "kr_search: cannot write KR_DUMP=%s\n", dp); return 2; }
  }
  float **cfs = (float **)xcalloc((size_t)ndur, sizeof(float *)), **nfs = (float **)xcalloc((size_t)ndur, sizeof(float *));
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
        int src = wh_statistics(&st, w, pulse, L, shift, c1, n1);
        if (src < 0) { fprintf(stderr, "%ld: dropout statistics failed\n", kic); return 1; }
        n_stat_nonfinite += src;   /* non-finite values: NaN counts as 0, +Inf exceeds any threshold */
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
    /* keep this duration's fold inputs for the search passes below */
    cfs[k] = (float *)xmalloc((size_t)3 * n * sizeof(float)); nfs[k] = (float *)xmalloc((size_t)3 * n * sizeof(float));
    memcpy(cfs[k], cf, (size_t)3 * n * sizeof(float)); memcpy(nfs[k], nf2, (size_t)3 * n * sizeof(float));
#ifdef KR_TPSVETO
    if (veto || vcheck) {   /* this duration's cadence weights and normal-resolution SES (hi-res pulse 1, unweighted) */
      vwc[k] = (double *)xmalloc((size_t)n * sizeof(double)); vses1[k] = (double *)xmalloc((size_t)n * sizeof(double));
      for (long i = 0; i < n; i++) { vwc[k][i] = wsr_d[3 * i]; vses1[k][i] = ch[3 * i] / nh[3 * i]; }
    }
#endif
    /* injected signals through this duration's whitening coefficients and de-emphasis (corr is linear
       in the flux for fixed coefficients; the normalization depends on the coefficients only) */
    for (int j = 0; j < ninj; j++) {
      if (!inj[j].have_sig) continue;
      if (wh_hires(&inj[j].st, w, width, ch, nh)) continue;     /* ch/nh are rebuilt per duration anyway */
      inj[j].cs[k] = (float *)xmalloc((size_t)3 * n * sizeof(float));
      for (long i = 0; i < 3 * n; i++) inj[j].cs[k][i] = (float)(ch[i] * wsr_d[i]);
    }
    int64_t badin = kf_check_inputs(cf, nf2, (int32_t)(3 * n));
    if (badin) { fprintf(stderr, "%ld %.2f: invalid fold input at %lld\n", kic, dur, (long long)badin - 1); status_ok = 0; free(cfs[k]); cfs[k] = NULL; }
    else n_valid++;
  }
  /* Time origin of lag 0 for each duration, as NASA's initialize_search_start_cadence_timestamp:
     the middle of the first cadence for an odd pulse width in cadences, its start for an even width
     (older dumps without t0start_mjd: start = middle - half a cadence). */
  if (isnan(t0s)) t0s = t0 - 0.5 / cpd;
  double *orig = (double *)xmalloc((size_t)ndur * sizeof(double));
  for (long k = 0; k < ndur; k++) orig[k] = ((long)lround(durs[k] * cph) % 2) ? t0 : t0s;
  /* Optional single-event list (KR_SES_PEAKS=N, off by default; 1..1000): per duration, the N strongest
     single-event statistics SES = corr / sqrt(norm^2) of the deemphasized fold inputs (before any
     search pass masks), one per event. Each pick suppresses its own event: the contiguous samples around
     it where SES stays above half the peak, and at least half a pulse width each side (so a broad event's
     lobes are one event, and an independent event separated by a valley is kept even if within a pulse
     width). Line: ses <kic> <dur_h> <rank> <ses> <time_mjd> <edge>, edge = 1 when the pulse window
     (+-half a pulse width, inclusive) contains a gap/fill sample or reaches the first or last sample, so its SES leans on filled or padded
     data (kept, not dropped: a real pulse can sit at a gap edge; downstream decides). */
  int ses_n = 0;
  if (getenv("KR_SES_PEAKS")) {
    char *e; long v = strtol(getenv("KR_SES_PEAKS"), &e, 10);
    if (*getenv("KR_SES_PEAKS") == '\0' || *e != '\0' || v < 0 || v > 1000) {
      fprintf(stderr, "kr_search: KR_SES_PEAKS must be an integer 0..1000, got '%s'\n", getenv("KR_SES_PEAKS")); return 2;
    }
    ses_n = (int)v;
  }
  if (ses_n > 0) {
    unsigned char *used = (unsigned char *)xmalloc((size_t)3 * n);
    double *sv = (double *)xmalloc((size_t)3 * n * sizeof(double));
    for (long k = 0; k < ndur; k++) {
      if (!cfs[k]) continue;
      long w = (long)lround(durs[k] * cph) * 3, hw = w / 2 > 3 ? w / 2 : 3;   /* pulse width, samples */
      for (long i = 0; i < 3 * n; i++) {
        double v = nfs[k][i] > 0 ? cfs[k][i] / sqrt((double)nfs[k][i]) : NAN;
        sv[i] = isfinite(v) ? v : NAN;
      }
      memset(used, 0, (size_t)3 * n);
      for (int r = 0; r < ses_n; r++) {
        long bi = -1; double bv = -1e30;
        for (long i = 0; i < 3 * n; i++)
          if (!used[i] && !isnan(sv[i]) && sv[i] > bv) { bv = sv[i]; bi = i; }
        if (bi < 0 || !(bv > 0)) break;          /* only dips (positive SES) are single events */
        int edge = (bi - hw <= 0) || (bi + hw >= 3 * n - 1);
        for (long i = bi - hw < 0 ? 0 : bi - hw; !edge && i <= bi + hw && i < 3 * n; i++) if (isnan(sv[i])) edge = 1;
        printf("ses %ld %.2f %d %.4f %.6f %d\n", kic, durs[k], r + 1, bv, orig[k] + ((double)bi / 3) / cpd, edge);
        /* Suppress this event: at least +-hw; beyond that, while SES stays above half the peak, bridging
           dips below it shorter than one pulse width that stay above a quarter of the peak (ringing of
           one event; a deeper valley means a separate event); never more than hw + 4 pulse widths each
           side (a high SES floor must not swallow other events). */
        double lv = 0.5 * bv;
        long cap = hw + 4 * w, a = bi, b = bi;
#define ABOVE(j) (!isnan(sv[j]) && sv[j] > lv)
        /* VALLEY(lo, hi): SES drops below a quarter of the peak somewhere in [lo, hi] -> two events */
#define VALLEY(lo, hi) ses_valley(sv, (lo), (hi), 0.25 * bv)
        while (a > 0 && bi - (a - 1) <= cap) {
          long j = a - 1, kk, hit = -1;
          if (bi - j <= hw || ABOVE(j)) { a = j; continue; }
          for (kk = j; kk >= 0 && j - kk < w && bi - kk <= cap; kk--) if (ABOVE(kk)) { hit = kk; break; }
          if (hit < 0 || VALLEY(hit, j)) break;   /* a deep valley between: a separate event */
          a = hit;
        }
        while (b < 3 * n - 1 && (b + 1) - bi <= cap) {
          long j = b + 1, kk, hit = -1;
          if (j - bi <= hw || ABOVE(j)) { b = j; continue; }
          for (kk = j; kk < 3 * n && kk - j < w && kk - bi <= cap; kk++) if (ABOVE(kk)) { hit = kk; break; }
          if (hit < 0 || VALLEY(j, hit)) break;
          b = hit;
        }
#undef ABOVE
#undef VALLEY
        for (long i = a; i <= b; i++) used[i] = 1;
      }
    }
    free(sv); free(used);
  }
  /* Search passes (DV's multiple-planet search, approximated): fold every duration and take the
     strongest detection; when its MES reaches the threshold, every fold-input sample whose pulse
     overlaps a window of 1.5 x the detected duration around one of its transits gets zero weight,
     in every duration, and the search repeats. The original inputs are kept, so that each pass's
     winner is also evaluated without the masks of earlier passes. */
  int maxpass = getenv("KR_PASSES") ? atoi(getenv("KR_PASSES")) : 6;
  int no_fold = getenv("KR_NO_FOLD") != NULL;
  double gpu_wait = 0;
  int gpu_fd = no_fold ? -1 : gpu_slot_acquire(&gpu_wait);
  double peak_min = getenv("KR_PEAK_MIN") ? atof(getenv("KR_PEAK_MIN")) : thr;
  if (no_fold) maxpass = 0;
  long nsr = 3 * n;
  float **cfs0 = (float **)xcalloc((size_t)ndur, sizeof(float *)), **nfs0 = (float **)xcalloc((size_t)ndur, sizeof(float *));
  long *npos0 = (long *)xcalloc((size_t)ndur, sizeof(long));
  for (long k = 0; k < ndur; k++) {
    if (!cfs[k]) continue;
    cfs0[k] = (float *)xmalloc((size_t)nsr * sizeof(float)); nfs0[k] = (float *)xmalloc((size_t)nsr * sizeof(float));
    memcpy(cfs0[k], cfs[k], (size_t)nsr * sizeof(float)); memcpy(nfs0[k], nfs[k], (size_t)nsr * sizeof(float));
    for (long i = 0; i < nsr; i++) npos0[k] += nfs[k][i] > 0;
  }
  for (int j = 0; j < ninj; j++) {
    double E = NAN, M = NAN, dE = 0, dM = 0;
    for (long k = 0; k < ndur; k++) {
      if (!cfs0[k]) continue;
      double m = mes_at(cfs0[k], nfs0[k], nsr, cpd, sr, orig[k], inj[j].P, inj[j].t0);
      if (isfinite(m) && !(m <= M)) { M = m; dM = durs[k]; }
      if (inj[j].cs[k]) {
        double e = mes_at(inj[j].cs[k], nfs0[k], nsr, cpd, sr, orig[k], inj[j].P, inj[j].t0);
        if (isfinite(e) && !(e <= E)) { E = e; dE = durs[k]; }
      }
    }
    printf("injmes %ld %d %.8f %.6f %.4f exp %.4f exp_dur %.2f meas %.4f meas_dur %.2f\n",
           kic, j, inj[j].P, inj[j].t0, inj[j].dur, E, dE, M, dM);
    if (dumpf) fprintf(dumpf, "injmes %ld %d %.17g %.17g %.17g exp %.17g exp_dur %.2f meas %.17g meas_dur %.2f\n",
                       kic, j, inj[j].P, inj[j].t0, inj[j].dur, E, dE, M, dM);
    for (long k = 0; k < ndur; k++) free(inj[j].cs[k]);
    free(inj[j].cs);
    if (inj[j].have_sig) wh_star_free(&inj[j].st);
  }
  free(inj);
  int grid_fail = 0;
#ifdef KR_TPSVETO
  /* KR_VETO_CHECK=<file>: the per-detection vetoes (src/tpsveto.c) at given ephemerides, on the unmasked
     fold inputs, without the search. Lines "<dur_h> <period_d> <epoch_mjd> [tag]"; dur_h 0 = every duration
     (the one with the largest MES is reported, as TPS's choice among durations). For each duration the lag
     within +-3 samples (one cadence) of the epoch with the largest MES is used. Output:
     vcheck <kic> <tag> <dur_h> <period_d> <epoch_mjd> <mes> ntr <k> stage <s> rs <x> chi2 <x> gof <x> pass <0|1> */
  if (vcheck) {
    FILE *vf = fopen(vcheck, "r");
    if (!vf) { fprintf(stderr, "kr_search: cannot read KR_VETO_CHECK=%s\n", vcheck); return 2; }
    char vl[512];
    while (fgets(vl, sizeof vl, vf)) {
      double vd, vP, vE; char tag[128] = "-";
      if (sscanf(vl, "%lf %lf %lf %127s", &vd, &vP, &vE, tag) < 3 || !(vP > 0)) continue;
      double bm = -INFINITY; long bk = -1; kf_q bpq = 0, blq = 0;
      for (long k = 0; k < ndur; k++) {
        if (!cfs[k] || (vd > 0 && fabs(durs[k] - vd) > 0.01)) continue;
        double ps = vP * cpd * sr, c0 = (vE - orig[k]) * cpd * sr;
        double lag0 = fmod(c0, ps); if (lag0 < 0) lag0 += ps;
        int32_t cap = (int32_t)(nsr / ps) + 3;
        int32_t *ix = (int32_t *)xmalloc((size_t)cap * 4); float *se = (float *)xmalloc((size_t)cap * 4);
        for (int dd = -3; dd <= 3; dd++) {
          double l = fmod(lag0 + dd, ps); if (l < 0) l += ps;
          double m = NAN;
          if (kf_find_ses(cfs[k], nfs[k], (int32_t)nsr, kf_to_q(ps), kf_to_q(l), ix, se, cap, &m) >= 0 && isfinite(m) &&
              (m > bm || (m == bm && durs[k] > durs[bk]))) { bm = m; bk = k; bpq = kf_to_q(ps); blq = kf_to_q(l); }
        }
        free(ix); free(se);
      }
      if (bk < 0) { printf("vcheck %ld %s %.2f %.8f %.6f nan ntr 0 stage -2 rs nan chi2 nan gof nan pass 0\n", kic, tag, vd, vP, vE); continue; }
      tv_result v;
      if (tv_evaluate(&TS, durs[bk], vwc[bk], cfs[bk], nfs[bk], nsr, bpq, blq, bm, &v)) v.pass = 0;
      printf("vcheck %ld %s %.2f %.8f %.6f %.4f ntr %d stage %d rs %.4f chi2 %.4f gof %.4f pass %d chi2raw %.6g dof2 %.6g gofraw %.6g gofdof %.6g\n",
             kic, tag, durs[bk], vP, orig[bk] + (kf_from_q(blq) / sr) / cpd, bm, v.ntr, v.stage, v.rs, v.chi2stat, v.gofstat,
             v.pass && bm >= thr, v.chi2, v.chi2dof, v.gof, v.gofdof);
    }
    fclose(vf);
  }
#endif
  /* KR_REWHITEN=1: after each detection, remove its transits from the flux and whiten again (DV's
     multiple-planet search gaps and refills the flux; masking the fold inputs alone keeps the removed
     planet in the whitening's noise estimate). Off by default (the frozen configuration). */
  int rewhite = getenv("KR_REWHITEN") && atoi(getenv("KR_REWHITEN")) > 0;
  int ndh = 0; long nrep_tot = 0;
  double *dh_pc = (double *)xcalloc((size_t)maxpass + 1, sizeof(double)), *dh_lag = (double *)xcalloc((size_t)maxpass + 1, sizeof(double));
  double *dh_d = (double *)xcalloc((size_t)maxpass + 1, sizeof(double));
  long *dh_k = (long *)xcalloc((size_t)maxpass + 1, sizeof(long));
  double *fluxm = NULL, *rbuf = NULL; unsigned char *repl = NULL;
  if (rewhite) {
    fluxm = (double *)xmalloc((size_t)n * sizeof(double)); memcpy(fluxm, flux, (size_t)n * sizeof(double));
    repl = (unsigned char *)xcalloc((size_t)n, 1); rbuf = (double *)xmalloc((size_t)n * sizeof(double));
  }
#ifdef KR_TPSVETO
  double vb_mes = -1, vb_p = 0, vb_e = 0, vb_d = 0;
#endif
  for (int pass = 1; pass <= maxpass; pass++) {
    double pb_mes = -1, pb_p = 0, pb_e = 0, pb_d = 0, pb_pc = 0, pb_lag = 0;
    long pb_k = -1; kf_q pb_pq = 0, pb_lq = 0;
#ifdef KR_TPSVETO
    double rb_mes = -1, rb_p = 0, rb_e = 0, rb_d = 0, rb_pc = 0, rb_lag = 0; long rb_k = -1; kf_q rb_pq = 0, rb_lq = 0;
    int vno_det = 0; tv_result pb_tv; memset(&pb_tv, 0, sizeof pb_tv);
#endif
    for (long k = 0; k < ndur; k++) {
      if (!cfs[k]) continue;
      double dur = durs[k], step; int32_t np;
      double *per = grid(dur, cph, cpd, sr, rho, (int32_t)n, (int32_t)nsr, &step, &np);
      if (np < 0) { fprintf(stderr, "%ld %.2f: period grid over its cap\n", kic, dur); grid_fail = 1; continue; }
      if (np == 0) {                      /* no trial period fits this duration and data span (NASA skips it too) */
        if (pass == 1) printf("fold %ld %.2f no-periods\n", kic, dur);
        free(per); continue;
      }
      kf_q *pq = (kf_q *)xmalloc((size_t)np * sizeof(kf_q));
      for (int32_t i = 0; i < np; i++) pq[i] = kf_to_q(per[i]);
      float *mx = (float *)xmalloc((size_t)np * 4), *mn = (float *)xmalloc((size_t)np * 4);
      kf_q *lx = (kf_q *)xmalloc((size_t)np * 8);
      double ms = 0, tf = now_s();
#ifdef FOLD_CPU
      int rc = kf_fold_periods(cfs[k], nfs[k], (int32_t)nsr, pq, np, kf_to_q(step), minses, mx, lx, mn, NULL, NULL, NULL, NULL, NULL);
#else
      int rc = !(getenv("KR_FOLD_SCREEN") && !atoi(getenv("KR_FOLD_SCREEN")))   /* screening fold unless KR_FOLD_SCREEN=0 */
        ? kfg_fold_periods_screen(cfs[k], nfs[k], (int32_t)nsr, pq, np, kf_to_q(step), minses, mx, lx, mn, NULL, NULL, NULL, NULL, NULL, &ms)
        : kfg_fold_periods(cfs[k], nfs[k], (int32_t)nsr, pq, np, kf_to_q(step), minses, mx, lx, mn, NULL, NULL, NULL, NULL, NULL, &ms);
#endif
      fold_s += now_s() - tf;
      if (rc) { fprintf(stderr, "%ld %.2f: fold failed\n", kic, dur); return 1; }
      int32_t bi = 0, nab = 0; float minm = 0;
      for (int32_t i = 0; i < np; i++) {
        if (mx[i] > mx[bi]) bi = i;          /* first (shortest) period on ties, as MATLAB's max */
        if (mx[i] >= thr) nab++;
        if (mn[i] < minm) minm = mn[i];
      }
      double pd = per[bi] / (sr * cpd), ep = orig[k] + (kf_from_q(lx[bi]) / sr) / cpd;
      if (dumpf) {
        fprintf(dumpf, "fold %ld %d %.2f np %d bi %d mes %.9g min %.9g period %.17g epoch %.17g nab %d h_mx %016llx h_mn %016llx h_lx %016llx\n",
                kic, pass, dur, np, bi, mx[bi], minm, pd, ep, nab, (unsigned long long)dump_fnv(mx, (size_t)np * 4),
                (unsigned long long)dump_fnv(mn, (size_t)np * 4), (unsigned long long)dump_fnv(lx, (size_t)np * sizeof(kf_q)));
        if (dump_arrays)
          for (int32_t i = 0; i < np; i++) {
            uint32_t a, b2; memcpy(&a, &mx[i], 4); memcpy(&b2, &mn[i], 4);
            fprintf(dumpf, "arr %ld %d %.2f %d %08x %08x %lld\n", kic, pass, dur, i, a, b2, (long long)lx[i]);
          }
      }
      if (pass == 1) {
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
          if (b < 0 || mx[b] < peak_min) break;
          pk[npk++] = b;
          printf("peak %ld %.2f %d %.4f %.8f %.6f\n", kic, dur, r + 1, mx[b], per[b] / (sr * cpd), orig[k] + (kf_from_q(lx[b]) / sr) / cpd);
          if (dumpf) fprintf(dumpf, "peak %ld %.2f %d %.9g %.17g %.17g\n", kic, dur, r + 1, mx[b], per[b] / (sr * cpd),
                             orig[k] + (kf_from_q(lx[b]) / sr) / cpd);
        }
        /* across durations the longer one wins ties: NASA loops over durations from the longest
           down with a strict improvement test */
        if (mx[bi] > best_mes || (mx[bi] == best_mes && dur > best_d)) { best_mes = mx[bi]; best_p = pd; best_e = ep; best_d = dur; }
      }
#ifdef KR_TPSVETO
      if (veto) {
        if (mx[bi] > rb_mes || (mx[bi] == rb_mes && dur > rb_d)) {
          rb_mes = mx[bi]; rb_p = pd; rb_e = ep; rb_d = dur; rb_pc = per[bi]; rb_lag = kf_from_q(lx[bi]); rb_k = k; rb_pq = pq[bi]; rb_lq = lx[bi];
        }
        vres R;
        double tvs = now_s();
        veto_duration(&TS, dur, cph, cpd, cfs[k], nfs[k], vwc[k], vses1[k], n, nsr, per, pq, np, step, minses, thr, mx,
                      vmaxloop, 2, vtmax, &R);
        double vp = kf_from_q(R.pq) / (sr * cpd), ve = orig[k] + (kf_from_q(R.lq) / sr) / cpd;
        printf("vfold %ld %d %.2f %.4f %.8f %.6f %d rs %.4f chi2 %.4f gof %.4f ntr %d stage %d evals %d removed %d exit %d s %.1f"
               " chi2raw %.6g dof2 %.6g gofraw %.6g gofdof %.6g\n",
               kic, pass, dur, R.mes, vp, ve, R.cand, R.tv.rs, R.tv.chi2stat, R.tv.gofstat, R.tv.ntr, R.tv.stage, R.nev, R.nrem,
               R.exitc, now_s() - tvs, R.tv.chi2, R.tv.chi2dof, R.tv.gof, R.tv.gofdof);
        if (R.cand && (R.mes > pb_mes || (R.mes == pb_mes && dur > pb_d))) {
          pb_mes = R.mes; pb_p = vp; pb_e = ve; pb_d = dur; pb_pc = kf_from_q(R.pq); pb_lag = kf_from_q(R.lq);
          pb_k = k; pb_pq = R.pq; pb_lq = R.lq; pb_tv = R.tv;
        }
      } else
#endif
      if (mx[bi] > pb_mes || (mx[bi] == pb_mes && dur > pb_d)) {
        pb_mes = mx[bi]; pb_p = pd; pb_e = ep; pb_d = dur; pb_pc = per[bi]; pb_lag = kf_from_q(lx[bi]);
        pb_k = k; pb_pq = pq[bi]; pb_lq = lx[bi];
      }
      free(per); free(pq); free(mx); free(mn); free(lx);
    }
#ifdef KR_TPSVETO
    if (veto && pb_mes < 0 && rb_mes >= 0) {   /* no duration passes the vetoes: report the raw winner, no detection */
      pb_mes = rb_mes; pb_p = rb_p; pb_e = rb_e; pb_d = rb_d; pb_pc = rb_pc; pb_lag = rb_lag; pb_k = rb_k; pb_pq = rb_pq; pb_lq = rb_lq;
      vno_det = 1;
    }
    if (veto && pass == 1 && !vno_det) { vb_mes = pb_mes; vb_p = pb_p; vb_e = pb_e; vb_d = pb_d; }
#endif
    if (pb_mes < 0) break;
    /* the winner's single events, now and on the original (unmasked) inputs: number counting,
       largest SES, MES without the largest event, MES and events without earlier masks, and the
       fraction of its duration's usable samples removed by earlier masks */
    int64_t cap = (int64_t)(3.0 * n / pb_pc) + 3, nev = 0, nev0 = 0;
    int32_t *eidx = (int32_t *)xmalloc((size_t)cap * sizeof(int32_t));
    float *eses = (float *)xmalloc((size_t)cap * sizeof(float));
    double mes_chk = 0, sesmax = 0, num = 0, den = 0, cmax = 0, nmax = 0, mes0 = 0;
    int64_t ne = kf_find_ses(cfs[pb_k], nfs[pb_k], (int32_t)nsr, pb_pq, pb_lq, eidx, eses, cap, &mes_chk);
    for (int64_t j = 0; j < ne; j++) {
      int32_t i = eidx[j];
      num += cfs[pb_k][i]; den += nfs[pb_k][i];
      if (nfs[pb_k][i] > 0) { nev++; if (eses[j] > sesmax) { sesmax = eses[j]; cmax = cfs[pb_k][i]; nmax = nfs[pb_k][i]; } }
    }
    double mes_wo = den - nmax > 0 ? (num - cmax) / sqrt(den - nmax) : 0;
    int64_t ne0 = kf_find_ses(cfs0[pb_k], nfs0[pb_k], (int32_t)nsr, pb_pq, pb_lq, eidx, eses, cap, &mes0);
    for (int64_t j = 0; j < ne0; j++) nev0 += nfs0[pb_k][eidx[j]] > 0;
    if (!(mes0 == mes0)) mes0 = 0;   /* no usable event at all */
    long npos = 0;
    for (long i = 0; i < nsr; i++) npos += nfs[pb_k][i] > 0;
    double masked = npos0[pb_k] > 0 ? 1.0 - (double)npos / (double)npos0[pb_k] : 0;
    free(eidx); free(eses);
    int det = pb_mes >= thr;               /* the decision this program acts on (float MES vs double threshold) */
#ifdef KR_TPSVETO
    if (veto) {
      if (vno_det) det = 0;
      printf("tce %ld %d %.2f %.6f %.8f %.6f %ld %.4f %.4f det %d mes_unmasked %.4f events_unmasked %ld masked_frac %.4f"
             " veto %d rs %.4f chi2 %.4f gof %.4f\n", kic, pass, pb_d, pb_mes, pb_p, pb_e, (long)nev, sesmax, mes_wo, det, mes0,
             (long)nev0, masked, !vno_det, pb_tv.rs, pb_tv.chi2stat, pb_tv.gofstat);
    } else
#endif
    printf("tce %ld %d %.2f %.6f %.8f %.6f %ld %.4f %.4f det %d mes_unmasked %.4f events_unmasked %ld masked_frac %.4f\n",
           kic, pass, pb_d, pb_mes, pb_p, pb_e, (long)nev, sesmax, mes_wo, det, mes0, (long)nev0, masked);
    if (dumpf) fprintf(dumpf, "tce %ld %d %.2f %.9g %.17g %.17g %ld %.17g %.17g det %d mes_unmasked %.17g events_unmasked %ld masked_frac %.17g\n",
                       kic, pass, pb_d, pb_mes, pb_p, pb_e, (long)nev, sesmax, mes_wo, det, mes0, (long)nev0, masked);
    if (!det || pass == maxpass) break;
    /* mask: for trial duration d (origin o_d), a sample i is removed when its pulse centre lies
       strictly inside (1.5 D + d)/2 of a transit centre of the detection (duration D, origin o_D):
       centre in d's samples = lag + j P + (o_D - o_d) cpd sr */
    dh_pc[ndh] = pb_pc; dh_lag[ndh] = pb_lag; dh_k[ndh] = pb_k; dh_d[ndh] = pb_d; ndh++;
    if (rewhite) {
      /* remove the detection's transits from the flux, whiten again, rebuild every duration's fold
         inputs and mask all detections so far on them */
      long nrep = remove_transits(fluxm, repl, lab, n, t0, cpd, cph, pb_p, pb_e, pb_d, rbuf);
      wh_star_free(&st);
      if (wh_star_init(&st, ctx, fluxm, lab, (int)n, out, ofill, (int)nf)) { fprintf(stderr, "%ld: rewhitening init failed\n", kic); return 1; }
      int nbad = 0;
      for (long k = 0; k < ndur; k++) {
        if (!cfs[k]) continue;
        int width = wh_pulse_width(cph, durs[k]), vw = wh_variance_window(width, varx);
        if (wh_whitening_coefficients(&st, vw, w) || wh_hires(&st, w, width, ch, nh)) { nbad++; continue; }
        for (long i = 0; i < 3 * n; i++) {
          double wv = wsr_d[i];
          cfs[k][i] = (float)(ch[i] * wv);
          nfs[k][i] = wv == 0 ? 0.0f : (float)(nh[i] * nh[i]);
        }
      }
      printf("rewhiten %ld %d cadences %ld total %ld failed_durations %d\n", kic, pass, nrep, (long)0 + nrep_tot + nrep, nbad);
      nrep_tot += nrep;
      for (int h = 0; h < ndh; h++)
        mask_detection(cfs, nfs, ndur, durs, orig, cph, cpd, sr, nsr, dh_pc[h], dh_lag[h], dh_k[h], dh_d[h]);
    } else
      mask_detection(cfs, nfs, ndur, durs, orig, cph, cpd, sr, nsr, pb_pc, pb_lag, pb_k, pb_d);
  }
  for (long k = 0; k < ndur; k++) { free(cfs0[k]); free(nfs0[k]); }
  free(cfs0); free(nfs0); free(npos0); free(orig);
  if (gpu_fd >= 0) close(gpu_fd);   /* releases the slot */
  for (long k = 0; k < ndur; k++) { free(cfs[k]); free(nfs[k]); }
  free(cfs); free(nfs);
  const char *status = !status_ok ? "fold-input" : n_valid == 0 ? "no-valid-durations" : grid_fail ? "grid-cap"
                     : (maxdrop > dthr || maxflare > dthr) ? "dropout-check" : no_fold ? "no-fold" : "ok";
  printf("best %ld %.2f %.4f %.8f %.6f\n", kic, best_d, best_mes, best_p, best_e);
#ifdef KR_TPSVETO
  if (veto && vb_mes >= 0) printf("vbest %ld %.2f %.4f %.8f %.6f\n", kic, vb_d, vb_mes, vb_p, vb_e);   /* NASA's TCE (nasatce) */
  if (veto || vcheck) { for (long k = 0; k < ndur; k++) { free(vwc[k]); free(vses1[k]); } free(vwc); free(vses1); }
#endif
  if (dumpf) { fprintf(dumpf, "best %ld %.2f %.9g %.17g %.17g\n", kic, best_d, best_mes, best_p, best_e); if (fclose(dumpf)) return 2; }
  printf("star %ld %s whiten_s %.2f fold_s %.2f max_dropout_stat %.4g max_flare_stat %.4g invalid_durations %d"
         " nonfinite_stats %d gpu_wait_s %.1f\n", kic, status, now_s() - tw0 - fold_s - gpu_wait, fold_s, maxdrop, maxflare,
         n_invalid, n_stat_nonfinite, gpu_wait);
  return 0;
}
