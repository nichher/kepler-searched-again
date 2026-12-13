/* Gate 3a: run NASA's fold kernel and kfold on one real star's SES inputs and compare.
 * Usage: fold_real <prefix> <duration_h> <n_long_cadences>   reads <prefix>.corr.f32/.norm2.f32
 * (super-resolution x3, float32). Prints agreement and the strongest periods. */
#include "../src/kfold.h"
#include "../ref/nasa_ref.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>

#define CAD_MIN 29.4243814
#define SR 3

static float *readf(const char *p, int32_t *n)
{
    FILE *f = fopen(p, "rb"); if (!f) { perror(p); exit(1); }
    fseek(f, 0, SEEK_END); long b = ftell(f); rewind(f);
    float *x = malloc(b); *n = (int32_t)(b / 4);
    if (fread(x, 4, *n, f) != (size_t)*n) { fprintf(stderr, "short read %s\n", p); exit(1); }
    fclose(f); return x;
}

/* compute_search_periods.m (DR25 parameters), same order as tests/c/synth.h, real n */
static double *grid(double dur_h, int32_t n_lc, int32_t n_sr, double *step, int32_t *np)
{
    const double rho = 0.95, cph = 60.0 / CAD_MIN, cpd = cph * 24.0;
    double dur_cad = dur_h * cph * SR;
    double minP_days = fmax((dur_h / 24.0) / 0.16, 0.5);
    double maxP_days_param = pow((dur_h / 24.0) / 0.01696, 3);
    double maxP_days_data = (ceil(n_lc / (3.0 - 1.0)) - 1.0) / cpd;
    double minP = minP_days * cpd * SR, maxP = fmin(maxP_days_param, maxP_days_data) * cpd * SR;
    double maxSep = 4.0 * (1.0 - rho) * dur_cad;
    *step = fmin((1.0 - rho) * dur_cad, 1.0);
    int32_t cap = 1 << 21; double *p = malloc(cap * sizeof(double)); int32_t k = 0;
    for (double P = minP; P <= maxP && k < cap;) {
        p[k++] = P;
        double nT = ceil((double)n_sr / P), dP = fmin(maxSep / nT, 1.0);
        if (dP == 1.0 && P < ceil(P)) P = ceil(P); else P += dP;
    }
    *np = k; return p;
}

static double wall(void) { return omp_get_wtime(); }

int main(int argc, char **argv)
{
    if (argc < 4) { fprintf(stderr, "usage: %s prefix dur_h n_lc\n", argv[0]); return 2; }
    char pc[512], pn[512]; snprintf(pc, sizeof pc, "%s.corr.f32", argv[1]); snprintf(pn, sizeof pn, "%s.norm2.f32", argv[1]);
    double dur_h = atof(argv[2]); int32_t n_lc = atoi(argv[3]), n, n2;
    float *cf = readf(pc, &n), *nf = readf(pn, &n2);
    if (n != n2 || n != n_lc * SR) { fprintf(stderr, "size mismatch %d %d %d\n", n, n2, n_lc * SR); return 2; }
    if (kf_check_inputs(cf, nf, n)) { fprintf(stderr, "invalid input at %lld\n", (long long)kf_check_inputs(cf, nf, n) - 1); return 2; }
    double *cd = malloc(n * 8), *nd = malloc(n * 8);
    for (int32_t i = 0; i < n; i++) { cd[i] = cf[i]; nd[i] = nf[i]; }

    double step; int32_t np; double *per = grid(dur_h, n_lc, n, &step, &np);
    kf_q *perq = malloc(np * sizeof(kf_q)); for (int32_t i = 0; i < np; i++) perq[i] = kf_to_q(per[i]);
    double *mx = calloc(np, 8), *mn = calloc(np, 8), *lx = calloc(np, 8), *ln = calloc(np, 8), *me = calloc(np, 8), *vf = calloc(np, 8), *h = calloc(300, 8);
    double t0 = wall();
    nasa_fold_all(cd, nd, n, per, np, step, 3, -10, 20, 0.1, 300, NULL, mx, mn, lx, ln, NULL, NULL, NULL, NULL, NULL, me, vf, h);
    double t_nasa = wall() - t0;
    float *kmx = calloc(np, 4), *kmn = calloc(np, 4), *kme = calloc(np, 4), *kvf = calloc(np, 4);
    kf_q *klx = calloc(np, 8), *kln = calloc(np, 8); double *kh = calloc(300, 8);
    kf_hist_spec hs = {-10, 20, 0.1, 300};
    t0 = wall();
    int rc = kf_fold_periods(cf, nf, n, perq, np, kf_to_q(step), 3, kmx, klx, kmn, kln, kme, kvf, &hs, kh);
    double t_kf = wall() - t0;
    if (rc) { fprintf(stderr, "kf_fold_periods failed\n"); return 1; }

    /* agreement */
    double dmes = 0, dme = 0, dvf = 0, dh = 0; int lag_diff = 0, lag_diff_bad = 0, nasa_drift = 0;
    for (int32_t i = 0; i < np; i++) {
        int64_t nph = kf_num_phases(perq[i], kf_to_q(step)), nc = 0;
        for (double L = 0; L < per[i]; L += step) nc++;
        int drift = nc != nph; nasa_drift += drift;
        double d1 = fabs(kmx[i] - mx[i]) / fmax(1.0, fabs(mx[i])); if (d1 > dmes) dmes = d1;
        double d2 = fabs(kmn[i] - mn[i]) / fmax(1.0, fabs(mn[i])); if (d2 > dmes) dmes = d2;
        if (fabs(kf_from_q(klx[i]) - lx[i]) > 1e-6) { lag_diff++; if (d1 > 1e-5 && !drift) lag_diff_bad++; }
        if (!drift) {
            if (me[i]) { double r = fabs(kme[i] - me[i]) / me[i]; if (r > dme) dme = r; }
            if (fabs(kvf[i] - vf[i]) > dvf) dvf = fabs(kvf[i] - vf[i]);
        }
    }
    for (int b = 0; b < 300; b++) if (fabs(kh[b] - h[b]) > dh) dh = fabs(kh[b] - h[b]);
    double cpd = 24.0 * 60.0 / CAD_MIN * SR;
    printf("dur %.1f h: %d periods (%.2f-%.1f d), step %.4f sr-cad | NASA %.2fs (1 thread) kfold %.2fs (%d threads)\n",
           dur_h, np, per[0] / cpd, per[np - 1] / cpd, step, t_nasa, t_kf, omp_get_max_threads());
    printf("  max rel |dMES| %.2e | best-lag differences %d (unexplained %d) | NASA phase-count drift on %d periods\n",
           dmes, lag_diff, lag_diff_bad, nasa_drift);
    printf("  mean-MES rel %.2e | valid-frac %.2e | histogram %.2e\n", dme, dvf, dh);
    /* top 5 periods by max MES (kfold), local maxima only */
    printf("  strongest periods (kfold | NASA):\n");
    int used[5] = {0}; int32_t top[5];
    for (int t = 0; t < 5; t++) {
        int32_t bi = -1;
        for (int32_t i = 0; i < np; i++) {
            int near = 0; for (int u = 0; u < t; u++) if (fabs(per[i] - per[top[u]]) < 0.02 * per[top[u]]) near = 1;
            if (!near && (bi < 0 || kmx[i] > kmx[bi])) bi = i;
        }
        top[t] = bi; (void)used;
        printf("    P = %.6f d  epoch(sr) %.3f  MES %.2f | P %.6f lag %.3f MES %.2f\n", per[bi] / cpd, kf_from_q(klx[bi]), kmx[bi],
               per[bi] / cpd, lx[bi], mx[bi]);
    }
    int ok = lag_diff_bad == 0 && dmes < 1e-4 && dme < 1e-4 && dvf < 1e-6 && dh < 1e-6;
    printf("  GATE 3a %s\n", ok ? "PASS" : "FAIL");
    return !ok;
}
