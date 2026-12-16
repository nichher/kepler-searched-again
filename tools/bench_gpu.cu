/* GPU fold benchmark + equivalence check against the CPU reference kfold.
 * Usage: bench_gpu <prefix> <n_long_cadences> [durations...]   (default: all 14 DR25 durations)
 * Reads <prefix>.corr.f32 / .norm2.f32 (x3 super-resolution). For each duration: DR25 period grid,
 * CPU kfold (all cores) vs GPU, every output compared; prints periods/s and the cost per star. */
#include "../src/kfold.h"
#include "../src/kfold_cuda.h"
#include <cuda_runtime.h>
#include <math.h>
#include <omp.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define CAD_MIN 29.4243814
#define SR 3
static float *readf(const char *p, int32_t *n) {
    FILE *f = fopen(p, "rb"); if (!f) { perror(p); exit(1); }
    fseek(f, 0, SEEK_END); long b = ftell(f); rewind(f);
    float *x = (float *)malloc(b); *n = (int32_t)(b / 4);
    if (fread(x, 4, *n, f) != (size_t)*n) exit(1); fclose(f); return x;
}
static double *grid(double dur_h, int32_t n_lc, int32_t n_sr, double *step, int32_t *np) {
    const double rho = 0.95, cph = 60.0 / CAD_MIN, cpd = cph * 24.0, dur_cad = dur_h * cph * SR;
    double minP = fmax((dur_h / 24.0) / 0.16, 0.5) * cpd * SR;
    double maxP = fmin(pow((dur_h / 24.0) / 0.01696, 3), (ceil(n_lc / 2.0) - 1.0) / cpd) * cpd * SR;
    double maxSep = 4.0 * (1.0 - rho) * dur_cad; *step = fmin((1.0 - rho) * dur_cad, 1.0);
    int32_t cap = 1 << 21, k = 0; double *p = (double *)malloc(cap * sizeof(double));
    for (double P = minP; P <= maxP && k < cap;) {
        p[k++] = P; double nT = ceil((double)n_sr / P), dP = fmin(maxSep / nT, 1.0);
        if (dP == 1.0 && P < ceil(P)) P = ceil(P); else P += dP;
    }
    *np = k; return p;
}
int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: %s prefix n_lc [dur_h...]\n", argv[0]); return 2; }
    char pc[512], pn[512]; snprintf(pc, 512, "%s.corr.f32", argv[1]); snprintf(pn, 512, "%s.norm2.f32", argv[1]);
    int32_t n, n2, n_lc = atoi(argv[2]); float *c = readf(pc, &n), *w = readf(pn, &n2);
    const int64_t ses_cap = (int64_t)n + 2; int32_t *ses_idx = (int32_t *)malloc(ses_cap * 4); float *ses_val = (float *)malloc(ses_cap * 4);
    if (n != n2) return 2;
    double all[14] = {1.5, 2.0, 2.5, 3.0, 3.5, 4.5, 5.0, 6.0, 7.5, 9.0, 10.5, 12.0, 12.5, 15.0};
    int nd = argc > 3 ? argc - 3 : 14; double durs[64];
    if (nd > 64) { fprintf(stderr, "at most 64 durations\n"); return 2; }
    for (int i = 0; i < nd; i++) durs[i] = argc > 3 ? atof(argv[3 + i]) : all[i];
    cudaDeviceProp prop; cudaGetDeviceProperties(&prop, 0);
    printf("GPU %s, %d SMs | CPU threads %d | %d samples\n", prop.name, prop.multiProcessorCount, omp_get_max_threads(), n);
    { kf_q P = kf_to_q(1000.0); float m; kf_q l; kfg_fold_periods(c, w, n, &P, 1, KF_ONE, 3, &m, &l, 0, 0, 0, 0, 0, 0, 0); } /* warm-up */
    double tot_gpu = 0, tot_cpu = 0; long long tot_p = 0; int bad = 0;
    printf("%-6s %9s %10s %10s %11s %12s %9s %6s\n", "dur_h", "periods", "cpu_s", "gpu_ms", "speedup", "max_rel_dMES", "lag_diff", "hist");
    for (int di = 0; di < nd; di++) {
        double step; int32_t np; double *per = grid(durs[di], n_lc, n, &step, &np);
        kf_q *pq = (kf_q *)malloc(np * 8); for (int i = 0; i < np; i++) pq[i] = kf_to_q(per[i]);
        float *a[8]; kf_q *l[4]; double ha[300], hb[300]; kf_hist_spec hs = {-10, 20, 0.1, 300};
        for (int i = 0; i < 8; i++) a[i] = (float *)malloc(np * 4); for (int i = 0; i < 4; i++) l[i] = (kf_q *)malloc(np * 8);
        const int gpu_only = getenv("GPU_ONLY") && atoi(getenv("GPU_ONLY"));
        double t0 = omp_get_wtime();
        if (!gpu_only && kf_fold_periods(c, w, n, pq, np, kf_to_q(step), 3, a[0], l[0], a[1], l[1], a[2], a[3], &hs, ha)) { printf("CPU reference error\n"); return 1; }
        double tc = omp_get_wtime() - t0, gms = 0;
        if (kfg_fold_periods(c, w, n, pq, np, kf_to_q(step), 3, a[4], l[2], a[5], l[3], a[6], a[7], &hs, hb, &gms)) { printf("GPU error\n"); return 1; }
        double dm = 0, dh = 0; int ld = 0, ld_bad = 0, cnt_bad = 0;
        const char *fname[4] = {"max_mes", "min_mes", "mean_mes_est", "valid_frac"}; double wv[4] = {0}; int wi[4] = {-1, -1, -1, -1};
        for (int i = 0; i < np && !gpu_only; i++) {
            /* valid fraction compared as integer phase counts; one phase may differ (float can round
               an |MES| ~ 1e-8 phase to exactly 0, which the CPU's NASA rule then drops) */
            const double nph = (double)kf_num_phases(pq[i], kf_to_q(step));
            const double dcount = fabs(llround((double)a[7][i] * nph) - llround((double)a[3][i] * nph));
            double r[4] = {fabs(a[4][i] - a[0][i]) / fmax(1.0, fabs(a[0][i])), fabs(a[5][i] - a[1][i]) / fmax(1.0, fabs(a[1][i])),
                           fabs(a[6][i] - a[2][i]) / fmax(1e-30, fabs(a[2][i])),
                           nph > 0 ? fmax(0.0, dcount - 1.0) / nph : fabs(a[7][i] - a[3][i])};
            if (dcount > 1) cnt_bad++;          /* more than one phase validity difference: a failure in itself */
            for (int f = 0; f < 4; f++) if (r[f] > wv[f] || r[f] != r[f]) { wv[f] = r[f] == r[f] ? r[f] : 1e30; wi[f] = i; }
            /* a different best/worst phase is allowed only for a near-tie: same MES within float rounding */
            /* a different lag passes only when the CPU's MES at the GPU's lag ties the CPU extremum */
            for (int e = 0; e < 2; e++) {
                kf_q gl = l[2 + e][i], cl = l[e][i];
                if (gl == cl) continue;
                ld++;
                double m = 0; kf_find_ses(c, w, n, pq[i], gl, ses_idx, ses_val, ses_cap, &m);
                if (gl < 0 || fabs(m - a[e][i]) > 1e-5 * fmax(1.0, fabs(a[e][i]))) ld_bad++;
            }
        }
        for (int f = 0; f < 4; f++) {
            dm = fmax(dm, wv[f]);
            if (wv[f] > 1e-5 && wi[f] >= 0) { int i = wi[f]; float *cv = f == 0 ? a[0] : f == 1 ? a[1] : f == 2 ? a[2] : a[3], *gv = f == 0 ? a[4] : f == 1 ? a[5] : f == 2 ? a[6] : a[7];
                printf("    worst %-12s P=%.6f cad  cpu %.9g  gpu %.9g  (lags cpu %.4f/%.4f gpu %.4f/%.4f, valid cpu %.6f gpu %.6f)\n", fname[f], per[i], cv[i], gv[i],
                       kf_from_q(l[0][i]), kf_from_q(l[1][i]), kf_from_q(l[2][i]), kf_from_q(l[3][i]), a[3][i], a[7][i]); }
        }
        for (int b = 0; b < 300 && !gpu_only; b++) dh = fmax(dh, fabs(ha[b] - hb[b]));
        printf("%-6.1f %9d %10.2f %10.1f %10.0fx %12.2e %5d/%-3d %6.0e\n", durs[di], np, tc, gms, tc / (gms / 1e3), dm, ld, ld_bad, dh);
        if (ld_bad || cnt_bad || dm > 1e-4 || dh > 1e-4) bad++;
        tot_gpu += gms / 1e3; tot_cpu += tc; tot_p += np;
        free(per); free(pq); for (int i = 0; i < 8; i++) free(a[i]); for (int i = 0; i < 4; i++) free(l[i]);
    }
    printf("TOTAL %lld periods: CPU %.1f s, GPU %.3f s (kernel) -> %.0f stars/hour/GPU for the full 14-duration fold\n",
           tot_p, tot_cpu, tot_gpu, 3600.0 / tot_gpu);
    printf("GPU EQUIVALENCE: %s\n", getenv("GPU_ONLY") && atoi(getenv("GPU_ONLY")) ? "not checked (GPU_ONLY)" : bad ? "FAIL" : "PASS");
    if (getenv("GPU_ONLY") && atoi(getenv("GPU_ONLY"))) return 3;   /* timing only: never a passing check */
    return bad != 0;
}
