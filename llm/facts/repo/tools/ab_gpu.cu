/* A/B timing of the GPU fold: baseline kernel (tools/kfold_cuda_baseline.cu, the version on main)
 * vs the candidate in src/kfold_cuda.cu, on the same data and GPU. Reports kernel time (best of 3)
 * per duration and checks the candidate against the baseline: lags identical except near-ties,
 * MES within 1e-6 relative, valid fraction and histogram identical.
 * Usage: ab_gpu <prefix> <n_long_cadences> [durations...] */
#include "../src/kfold.h"
#include "../src/kfold_cuda.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
extern "C" int kfg_fold_periods_base(const float *, const float *, int32_t, const kf_q *, int32_t, kf_q, int32_t,
                                     float *, kf_q *, float *, kf_q *, float *, float *, const kf_hist_spec *, double *, double *);
#define CAD_MIN 29.4243814
#define SR 3
static float *readf(const char *p, int32_t *n) {
    FILE *f = fopen(p, "rb"); if (!f) { perror(p); exit(1); }
    fseek(f, 0, SEEK_END); long b = ftell(f); rewind(f);
    float *x = (float *)malloc(b); *n = (int32_t)(b / 4); if (fread(x, 4, *n, f) != (size_t)*n) exit(1); fclose(f); return x;
}
static double *grid(double dur_h, int32_t n_lc, int32_t n_sr, double *step, int32_t *np) {
    const double rho = 0.95, cph = 60.0 / CAD_MIN, cpd = cph * 24.0, dur_cad = dur_h * cph * SR;
    double minP = fmax((dur_h / 24.0) / 0.16, 0.5) * cpd * SR;
    double maxP = fmin(pow((dur_h / 24.0) / 0.01696, 3), (ceil(n_lc / 2.0) - 1.0) / cpd) * cpd * SR;
    double maxSep = 4.0 * (1.0 - rho) * dur_cad; *step = fmin((1.0 - rho) * dur_cad, 1.0);
    int32_t cap = 1 << 21, k = 0; double *p = (double *)malloc(cap * sizeof(double));
    for (double P = minP; P <= maxP && k < cap;) { p[k++] = P; double nT = ceil((double)n_sr / P), dP = fmin(maxSep / nT, 1.0);
        if (dP == 1.0 && P < ceil(P)) P = ceil(P); else P += dP; }
    *np = k; return p;
}
int main(int argc, char **argv) {
    if (argc < 3) return 2;
    char pc[512], pn[512]; snprintf(pc, 512, "%s.corr.f32", argv[1]); snprintf(pn, 512, "%s.norm2.f32", argv[1]);
    int32_t n, n2, n_lc = atoi(argv[2]); float *c = readf(pc, &n), *w = readf(pn, &n2);
    double all[14] = {1.5, 2.0, 2.5, 3.0, 3.5, 4.5, 5.0, 6.0, 7.5, 9.0, 10.5, 12.0, 12.5, 15.0};
    int nd = argc > 3 ? argc - 3 : 14; if (nd > 64) return 2; double durs[64];
    for (int i = 0; i < nd; i++) durs[i] = argc > 3 ? atof(argv[3 + i]) : all[i];
    double tb_all = 0, tn_all = 0; int bad = 0;
    printf("%-6s %9s %10s %10s %8s %11s %8s\n", "dur_h", "periods", "base_ms", "new_ms", "speedup", "max_rel_d", "lag_diff");
    for (int di = 0; di < nd; di++) {
        double step; int32_t np; double *per = grid(durs[di], n_lc, n, &step, &np);
        kf_q *pq = (kf_q *)malloc(np * 8); for (int i = 0; i < np; i++) pq[i] = kf_to_q(per[i]);
        float *a[8]; kf_q *l[4]; double ha[300], hb[300]; kf_hist_spec hs = {-10, 20, 0.1, 300};
        for (int i = 0; i < 8; i++) a[i] = (float *)malloc(np * 4); for (int i = 0; i < 4; i++) l[i] = (kf_q *)malloc(np * 8);
        double tb = 1e30, tn = 1e30, ms;
        for (int r = 0; r < 3; r++) {
            if (kfg_fold_periods_base(c, w, n, pq, np, kf_to_q(step), 3, a[0], l[0], a[1], l[1], a[2], a[3], &hs, ha, &ms)) return 1; tb = fmin(tb, ms);
            if (kfg_fold_periods(c, w, n, pq, np, kf_to_q(step), 3, a[4], l[2], a[5], l[3], a[6], a[7], &hs, hb, &ms)) return 1; tn = fmin(tn, ms);
        }
        double dm = 0; int ld = 0, ldb = 0;
        for (int i = 0; i < np; i++) {
            double r0 = fabs(a[4][i] - a[0][i]) / fmax(1.0, fabs(a[0][i])), r1 = fabs(a[5][i] - a[1][i]) / fmax(1.0, fabs(a[1][i]));
            double r2 = fabs(a[6][i] - a[2][i]) / fmax(1e-30, fabs(a[2][i]));
            dm = fmax(dm, fmax(r0, fmax(r1, r2))); if (a[7][i] != a[3][i]) dm = fmax(dm, 1.0);
            if (l[2][i] != l[0][i]) { ld++; if (r0 > 1e-6) ldb++; }
            if (l[3][i] != l[1][i]) { ld++; if (r1 > 1e-6) ldb++; }
        }
        for (int b = 0; b < 300; b++) if (ha[b] != hb[b]) dm = fmax(dm, 1.0);
        printf("%-6.1f %9d %10.1f %10.1f %7.2fx %11.2e %5d/%-3d\n", durs[di], np, tb, tn, tb / tn, dm, ld, ldb);
        if (dm > 1e-6 || ldb) bad++;
        tb_all += tb; tn_all += tn;
        free(per); free(pq); for (int i = 0; i < 8; i++) free(a[i]); for (int i = 0; i < 4; i++) free(l[i]);
    }
    printf("TOTAL base %.1f ms, new %.1f ms: %.2fx\nA/B MATCH: %s\n", tb_all, tn_all, tb_all / tn_all, bad ? "FAIL" : "PASS");
    return bad != 0;
}
