/* Kernel equivalence: kfold vs NASA's unmodified fold kernel, all three modes.
 *
 * Two comparisons per pulse duration:
 *   logic     NASA fed the float32 values (promoted to double), so both see identical
 *             inputs; differences can only come from logic or float32 output rounding.
 *   precision NASA fed its original doubles, kfold its float32 copies.
 * Every mismatch in best period/phase is classified; only unexplained ones fail.
 * Usage: test_kernel_equiv [stride]   (stride 1 = full DR25 grids; default 60)        */
#include <stdio.h>
#include <string.h>
#include <time.h>
#include "../../src/kfold.h"
#include "../../ref/nasa_ref.h"
#include "synth.h"

static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }
static int failures = 0;
#define CHECK(cond, ...) do { if (!(cond)) { failures++; printf("    FAIL: " __VA_ARGS__); printf("\n"); } } while (0)

/* Does NASA's running-sum lag `lag_d` select different samples than the exact lag? */
static int rounding_edge(double lag_d, double P_d, kf_q lag_q, kf_q P_q, int32_t n)
{
    double c = lag_d; kf_q q = lag_q, last = (kf_q)(n - 1) << KF_SHIFT;
    for (; c <= n - 1 && q <= last; c += P_d, q += P_q)
        if ((int)(c + 0.5) != (int)((q + KF_HALF) >> KF_SHIFT)) return 1;
    return (c <= n - 1) != (q <= last);
}

typedef struct { int periods, ties, edges, nasa_extra, unexplained; double max_dmes; double t_nasa, t_kf; } stats;

/* NASA's phase count: its loop is for (lag = 0; lag < P; lag += step), in double */
static int64_t nasa_phase_count(double P, double step)
{
    int64_t c = 0; for (double lag = 0.0; lag < P; lag += step) c++;
    return c;
}

static stats compare_all(const sy_data *d, const sy_grid *g, const int32_t *sel, int ns, int logic)
{
    stats s = {0};
    double *per = malloc(ns * sizeof(double)); kf_q *perq = malloc(ns * sizeof(kf_q));
    for (int i = 0; i < ns; i++) { per[i] = g->periods[sel[i]]; perq[i] = kf_to_q(per[i]); }
    double *mx = calloc(ns, 8), *mn = calloc(ns, 8), *lx = calloc(ns, 8), *ln = calloc(ns, 8), *me = calloc(ns, 8), *vf = calloc(ns, 8), *h = calloc(300, 8);
    double t0 = now();
    nasa_fold_all(logic ? d->corr_fd : d->corr, logic ? d->norm2_fd : d->norm2, d->n, per, ns, g->step, 3, -10, 20, 0.1, 300,
                  NULL, mx, mn, lx, ln, NULL, NULL, NULL, NULL, NULL, me, vf, h);
    s.t_nasa = now() - t0;
    float *kmx = calloc(ns, 4), *kmn = calloc(ns, 4), *kme = calloc(ns, 4), *kvf = calloc(ns, 4);
    kf_q *klx = calloc(ns, 8), *kln = calloc(ns, 8); double *kh = calloc(300, 8);
    kf_hist_spec hs = {-10, 20, 0.1, 300};
    kf_q stepq = kf_to_q(g->step);
    t0 = now();
    CHECK(kf_fold_periods(d->corrf, d->norm2f, d->n, perq, ns, stepq, 3, kmx, klx, kmn, kln, kme, kvf, &hs, kh) == 0,
          "kf_fold_periods returned an error");
    s.t_kf = now() - t0;
    s.periods = ns;
    /* secondary outputs: min lag, mean MES estimate, valid fraction. NASA's phase count can be
       off by one (drift in its running-sum lag), so those periods are compared on max/min only. */
    int min_lag_bad = 0, vf_bad = 0; double me_rel = 0;
    for (int i = 0; i < ns; i++) {
        int64_t nph = kf_num_phases(perq[i], stepq);
        int knife = nasa_phase_count(per[i], g->step) != nph;   /* NASA ran a different number of phases */
        if (fabs(kf_from_q(kln[i]) - ln[i]) >= 1e-6 && fabs(kmn[i] - mn[i]) >= 1e-5
            && !rounding_edge(ln[i], per[i], kf_to_q(ln[i]), perq[i], d->n)
            && !(ln[i] >= kf_from_q((nph - 1) * stepq) + 0.5 * g->step)) min_lag_bad++;
        if (knife) continue;
        if (me[i] != 0) { double r = fabs(kme[i] - me[i]) / fabs(me[i]); if (r > me_rel) me_rel = r;
            if (r > 1e-5) printf("    mean-MES diff P=%.6f rel %.3g vf nasa %.8f kfold %.8f nph %lld\n", per[i], r, vf[i], kvf[i], (long long)nph); }
        else if (kme[i] != 0) me_rel = 1;
        if (fabs(kvf[i] - vf[i]) > 1e-6) { vf_bad++; printf("    vf diff P=%.6f nasa %.8f kfold %.8f (%.2f phases)\n", per[i], vf[i], kvf[i], (kvf[i]-vf[i])*nph); }
    }
    CHECK(min_lag_bad == 0, "%d unexplained min-MES lag mismatches", min_lag_bad);
    CHECK(me_rel < (logic ? 1e-5 : 1e-4), "mean MES estimate differs by relative %.3g", me_rel);
    CHECK(vf_bad == 0, "%d valid-fraction mismatches where NASA ran the same phases", vf_bad);
    for (int i = 0; i < ns; i++) {
        double dm = fabs(kmx[i] - mx[i]); if (dm > s.max_dmes) s.max_dmes = dm;
        double dn = fabs(kmn[i] - mn[i]); if (dn > s.max_dmes) s.max_dmes = dn;
        int same_lag = fabs(kf_from_q(klx[i]) - lx[i]) < 1e-6;
        if (!same_lag) {
            int64_t nph = kf_num_phases(perq[i], stepq);
            if (lx[i] >= kf_from_q((nph - 1) * stepq) + 0.5 * g->step) s.nasa_extra++;    /* NASA's drift added a phase */
            else if (dm < 1e-5) s.ties++;
            else if (rounding_edge(lx[i], per[i], kf_to_q(lx[i]), perq[i], d->n)) s.edges++;
            else { s.unexplained++; if (s.unexplained <= 3) printf("    unexplained: P=%.6f nasa lag %.6f mes %.6f | kfold lag %.6f mes %.6f\n", per[i], lx[i], mx[i], kf_from_q(klx[i]), kmx[i]); }
        }
    }
    double tol = logic ? 1e-5 : 1e-4, hd = 0; for (int b = 0; b < 300; b++) if (fabs(kh[b] - h[b]) > hd) hd = fabs(kh[b] - h[b]);
    CHECK(s.max_dmes <= tol, "max |dMES| %.3g > %.0e", s.max_dmes, tol);
    CHECK(s.unexplained == 0, "%d unexplained best-phase mismatches", s.unexplained);
    if (logic) CHECK(hd < 1e-6, "MES histogram differs by %.3g", hd);
    free(per); free(perq); free(mx); free(mn); free(lx); free(ln); free(me); free(vf); free(h);
    free(kmx); free(kmn); free(kme); free(kvf); free(klx); free(kln); free(kh);
    return s;
}

/* fold_phases and find_ses on a handful of periods, logic comparison */
static void compare_phases_and_ses(const sy_data *d, const sy_grid *g, int *n_overflow, int *n_under)
{
    int np = 24; double *pp = malloc(np * sizeof(double));
    for (int i = 0; i < 24; i++) pp[i] = g->periods[(int64_t)i * (g->n - 1) / 23];   /* includes the shortest and longest */
    kf_q stepq = kf_to_q(g->step);
    for (int i = 0; i < np; i++) {
        double P = pp[i]; kf_q Pq = kf_to_q(P);
        int64_t nph = kf_num_phases(Pq, stepq); size_t cap = (size_t)(nph > 0 ? nph : 0) + 8;
        double *nm = malloc(cap * 8), *nl = malloc(cap * 8);
        for (size_t j = 0; j < cap; j++) nm[j] = nl[j] = NAN;
        nasa_fold_phases(d->corr_fd, d->norm2_fd, d->n, &P, 1, g->step, 3, 0, 0, 0, 0, nm, NULL, NULL, NULL, NULL, nl, NULL, NULL, NULL, NULL, NULL, NULL, NULL);
        int64_t nasa_written = 0; while ((size_t)nasa_written < cap && !isnan(nl[nasa_written])) nasa_written++;
        float *km = malloc(cap * 4); kf_q *kl = malloc(cap * 8);
        int64_t kn = kf_fold_phases(d->corrf, d->norm2f, d->n, Pq, stepq, 3, km, kl, cap);
        CHECK(kn == nph, "kf_fold_phases count %lld != ceil(P/step) %lld", (long long)kn, (long long)nph);
        if (nasa_written != kn) {
            double ratio = P / g->step, edge = fabs(ratio - floor(ratio + 0.5));
            int knife = edge < 1e-9;                      /* P/step sits on an integer: rounding decides */
            if (nasa_written > kn) (*n_overflow)++; else (*n_under)++;
            printf("    note: NASA wrote %lld phases where exactly %lld exist (P=%.15g, P/step=%.12f) -- %s\n",
                   (long long)nasa_written, (long long)nph, P, ratio,
                   nasa_written > kn ? "writes past its buffer" : "skips the last phase");
            CHECK(knife, "NASA phase-count mismatch away from an integer P/step (unexplained)");
        }
        int64_t best = 0; double maxd = 0;
        for (int64_t j = 0; j < kn && j < nasa_written; j++) {
            double dd = fabs(km[j] - nm[j]); if (dd > maxd) maxd = dd;
            if (km[j] > km[best]) best = j;
        }
        CHECK(maxd < 1e-5, "fold_phases max |dMES| %.3g at P=%.6f", maxd, P);
        /* find_ses at kfold's best lag, NASA at the same lag */
        double lag = kf_from_q(kl[best]), nmes = 0; int nt = 0, nsm = 0;
        nasa_fold_one(d->corr_fd, d->norm2_fd, d->n, &P, 1, lag, 0, 0, 0, 0, 0, &nmes, NULL, NULL, NULL, NULL, NULL, &nt, &nsm, NULL, NULL, NULL, NULL, NULL);
        double *nidx = malloc((nt + 1) * 8), *nses = malloc((nt + 1) * 8);
        nasa_fold_one(d->corr_fd, d->norm2_fd, d->n, &P, 1, lag, 0, 0, 0, 0, 0, &nmes, NULL, NULL, NULL, NULL, NULL, &nt, &nsm, nidx, nses, NULL, NULL, NULL);
        int32_t *kidx = malloc((nt + 4) * 4); float *kses = malloc((nt + 4) * 4); double kmes;
        int64_t kt = kf_find_ses(d->corrf, d->norm2f, d->n, Pq, kl[best], kidx, kses, nt + 4, &kmes);
        CHECK(kt == nt, "find_ses transit count %lld vs NASA %d (P=%.6f)", (long long)kt, nt, P);
        int idx_bad = 0; double sesd = 0;
        for (int j = 0; j < nt && j < kt; j++) { if (kidx[j] != (int32_t)nidx[j]) idx_bad++; if (fabs(kses[j] - nses[j]) > sesd) sesd = fabs(kses[j] - nses[j]); }
        CHECK(idx_bad == 0, "find_ses: %d sample indices differ (P=%.6f)", idx_bad, P);
        CHECK(sesd < 1e-5 && fabs(kmes - nmes) < 1e-5, "find_ses values differ: ses %.3g mes %.3g", sesd, fabs(kmes - nmes));
        free(nm); free(nl); free(km); free(kl); free(nidx); free(nses); free(kidx); free(kses);
    }
    free(pp);
}

int main(int argc, char **argv)
{
    int stride = argc > 1 ? atoi(argv[1]) : 60;
    const double planets[3][3] = {{37.123, 12.3, 2.0}, {3.71, 0.9, 1.2}, {211.0, 140.0, 4.0}};
    sy_data d = sy_make(20261212, 3, planets);
    int64_t bad = kf_check_inputs(d.corrf, d.norm2f, d.n);
    CHECK(bad == 0, "synthetic inputs violate kfold input rules at %lld", (long long)bad);
    const double durs[] = {1.5, 2.0, 2.5, 3.0, 3.5, 4.5, 5.0, 6.0, 7.5, 9.0, 10.5, 12.0, 12.5, 15.0};   /* DR25 trial pulses */
    const int n_durs = (int)(sizeof durs / sizeof *durs);
    printf("kernel equivalence, %d super-res samples, grid stride %d\n", d.n, stride);
    printf("%-6s %-9s %8s %10s %5s %6s %10s %12s %8s %8s\n", "dur h", "mode", "periods", "max|dMES|", "ties", "edges", "NASA+phase", "unexplained", "NASA s", "kfold s");
    int total_overflow = 0, total_under = 0;
    for (int di = 0; di < n_durs; di++) {
        sy_grid g = sy_dr25_grid(durs[di], d.n);
        int32_t *sel = malloc(g.n * sizeof(int32_t)); int ns = 0;
        for (int32_t i = 0; i < g.n; i++) if (i % stride == 0 || i < 100 || i >= g.n - 100) sel[ns++] = i;
        for (int logic = 1; logic >= 0; logic--) {
            stats s = compare_all(&d, &g, sel, ns, logic);
            printf("%-6.1f %-9s %8d %10.2e %5d %6d %10d %12d %8.2f %8.2f\n", durs[di], logic ? "logic" : "precision",
                   s.periods, s.max_dmes, s.ties, s.edges, s.nasa_extra, s.unexplained, s.t_nasa, s.t_kf);
        }
        compare_phases_and_ses(&d, &g, &total_overflow, &total_under);
        free(sel); free(g.periods);
    }
    printf("\nNASA fold_phases: %d overrun(s), %d skipped last phase(s); all must sit on an integer P/step\n", total_overflow, total_under);
    CHECK(total_overflow >= 1, "the known overflow (2.5 h pulse, shortest period) did not reproduce");
    sy_free(&d);
    printf("%s (%d failure%s)\n", failures ? "KERNEL EQUIVALENCE: FAIL" : "KERNEL EQUIVALENCE: PASS", failures, failures == 1 ? "" : "s");
    return failures != 0;
}
