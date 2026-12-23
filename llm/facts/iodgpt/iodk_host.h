/* iodk_host.h: host-side preparation shared by the CPU and GPU drivers (plain C, valid C++). Builds, once per chunk, the
 * spline coefficients of the iodine atlas window and of the template. Runs on the CPU in both builds, so both hand the
 * kernel the same bits. */
#ifndef IODK_HOST_H
#define IODK_HOST_H
#include "iodk_kernel.h"
#include <stdlib.h>
#include <string.h>

/* not-a-knot cubic spline, piecewise polynomials c[4][n-1]; work needs 3n */
static int iodk_spline_build(int n, const double *x, const double *y, double *c, double *work) {
    double *a = work, *b = work + n, *m = work + 2 * n;
    double *c0 = c, *c1 = c + (n - 1), *c2 = c + 2 * (n - 1), *c3 = c + 3 * (n - 1);
    double h0, h1, hl, hk, prev_b = 0, prev_a = 0;
    int i;
    if (n < 4) return -1;
    h0 = x[1] - x[0]; h1 = x[2] - x[1]; hl = x[n - 1] - x[n - 2]; hk = x[n - 2] - x[n - 3];
    for (i = 1; i <= n - 2; i++) {
        double hm = x[i] - x[i - 1], hp = x[i + 1] - x[i];
        double low = hm, dia = 2 * (hm + hp), up = hp, den;
        double rhs = 3 * ((y[i + 1] - y[i]) / hp - (y[i] - y[i - 1]) / hm);
        if (i == 1) { dia += hm * (1 + h0 / h1); up -= hm * h0 / h1; low = 0; }
        if (i == n - 2) { dia += hp * (1 + hl / hk); low -= hp * hl / hk; up = 0; }
        den = dia - low * prev_a;
        prev_a = a[i] = up / den;
        prev_b = b[i] = (rhs - low * prev_b) / den;
    }
    m[n - 2] = b[n - 2];
    for (i = n - 3; i >= 1; i--) m[i] = b[i] - a[i] * m[i + 1];
    m[0] = (1 + h0 / h1) * m[1] - (h0 / h1) * m[2];
    m[n - 1] = (1 + hl / hk) * m[n - 2] - (hl / hk) * m[n - 3];
    for (i = 0; i < n - 1; i++) {
        double h = x[i + 1] - x[i];
        c0[i] = y[i];
        c1[i] = (y[i + 1] - y[i]) / h - h * (2 * m[i] + m[i + 1]) / 3;
        c2[i] = m[i];
        c3[i] = (m[i + 1] - m[i]) / (3 * h);
    }
    return 0;
}

typedef struct {
    int n, ntem;
    int *afirst, *an;      /* atlas window of each chunk: first knot and number of knots (0: chunk not usable) */
    long *aoff;            /* offset of the chunk's atlas coefficients in ac */
    double *ac, *tc;       /* pooled atlas coefficients; template coefficients [n][4*(ntem-1)] */
    long nac;
} iodk_prep;

static void iodk_prep_free(iodk_prep *q) {
    free(q->afirst); free(q->an); free(q->aoff); free(q->ac); free(q->tc);
    memset(q, 0, sizeof *q);
}

/* window [n][2]: wavelengths the atlas window of each chunk must enclose (the ends of the starting model) */
static int iodk_prepare(iodk_prep *q, int n, const double *awave, const double *aflux, int natlas, const double *twave,
                        const double *tflux, int ntem, const double *window) {
    int i, j, maxn = ntem;
    long tot = 0;
    double *work;
    memset(q, 0, sizeof *q);
    q->n = n; q->ntem = ntem;
    q->afirst = (int *)calloc(n, sizeof(int)); q->an = (int *)calloc(n, sizeof(int)); q->aoff = (long *)calloc(n + 1, sizeof(long));
    q->tc = (double *)calloc((size_t)n * 4 * (ntem - 1), sizeof(double));
    if (!q->afirst || !q->an || !q->aoff || !q->tc) { iodk_prep_free(q); return -1; }
    for (i = 0; i < n; i++) {
        double a = window[2 * i], b = window[2 * i + 1];
        int first, last, m = 0;
        if (a < b && a >= awave[0] && b <= awave[natlas - 1]) {
            first = iodk_bracket(natlas, awave, a - 0.15); /* +-0.15 A is 8 km/s: ample room for the fit to move */
            last = iodk_bracket(natlas, awave, b + 0.15) + 1;
            m = last - first + 1;
            if (m > 8192 || m < 4) m = 0;
            q->afirst[i] = first;
        }
        for (j = 0; m && j < ntem; j++) if (!iodk_finite(twave[(size_t)i * ntem + j]) || !iodk_finite(tflux[(size_t)i * ntem + j])) m = 0;
        q->an[i] = m; q->aoff[i] = tot; tot += m ? 4 * (m - 1) : 0;
        if (m > maxn) maxn = m;
    }
    q->aoff[n] = tot; q->nac = tot;
    q->ac = (double *)calloc(tot > 0 ? tot : 1, sizeof(double));
    work = (double *)malloc(3 * (size_t)maxn * sizeof(double));
    if (!q->ac || !work) { free(work); iodk_prep_free(q); return -1; }
    for (i = 0; i < n; i++) {
        int m = q->an[i], f = q->afirst[i];
        double s = 0, *ac = q->ac + q->aoff[i], *tc = q->tc + (size_t)i * 4 * (ntem - 1);
        if (!m) continue;
        for (j = f; j < f + m; j++) s += aflux[j];
        s /= m;
        if (iodk_spline_build(m, awave + f, aflux + f, ac, work)) { q->an[i] = 0; continue; }
        for (j = 0; j < 4 * (m - 1); j++) ac[j] /= s;
        s = 0;
        for (j = 0; j < ntem; j++) s += tflux[(size_t)i * ntem + j];
        s /= ntem;
        if (iodk_spline_build(ntem, twave + (size_t)i * ntem, tflux + (size_t)i * ntem, tc, work)) { q->an[i] = 0; continue; }
        for (j = 0; j < 4 * (ntem - 1); j++) tc[j] /= s;
    }
    free(work);
    return 0;
}
#endif
