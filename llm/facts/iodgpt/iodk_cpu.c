/* CPU driver of the shared kernel: one chunk per OpenMP task. Same entry point as the GPU driver (iodk_cuda.cu). */
#include "iodk_host.h"
#ifdef _OPENMP
#include <omp.h>
#endif
const char *iodk_backend(void) { return "cpu"; }
int iodk_version(void) { return IODK_VERSION; }
#define ROW(a, s) ((a) ? (a) + (size_t)i * (s) : NULL)
int iodk_fit_many(const iodk_cfg *c, int n, const double *awave, const double *aflux, int natlas, const double *flux, const double *sw,
                  const double *twave, const double *tflux, int ntem, const double *window, const double *ltab, double *p,
                  const unsigned char *vary, const double *lo, const double *hi, const double *pm, const double *ps, double *err,
                  double *chi2, int *neval, int *status, double *model, int nth) {
    iodk_prep q;
    int np = iodk_np(c), nk = iodk_nk(c), npix = c->npix, fail = 0;
    long nws = iodk_ws_size(c);
    if (c->pad < c->hw || npix < 4 || c->os < 2 || c->os % 2 || c->nlsf > IODK_MAXLSF) return -1;
    if (iodk_prepare(&q, n, awave, aflux, natlas, twave, tflux, ntem, window)) return -1;
    (void)nth;
#pragma omp parallel num_threads(nth > 0 ? nth : omp_get_max_threads())
    {
        double *ws = (double *)malloc(nws * sizeof(double));
#pragma omp for schedule(dynamic, 8)
        for (int i = 0; i < n; i++) {
            iodk_chunk k;
            int s = IODK_NAN, j;
            if (ws && q.an[i]) {
                k.flux = flux + (size_t)i * npix; k.sw = sw + (size_t)i * npix;
                k.ax = awave + q.afirst[i]; k.ac = q.ac + q.aoff[i]; k.an = q.an[i];
                k.tx = twave + (size_t)i * ntem; k.tc = q.tc + (size_t)i * 4 * (ntem - 1); k.tn = ntem;
                k.ltab = ROW(ltab, nk); k.lo = lo + (size_t)i * np; k.hi = hi + (size_t)i * np; k.pm = ROW(pm, np); k.ps = ROW(ps, np);
                k.vary = vary + (size_t)i * np;
                s = iodk_fit(c, &k, p + (size_t)i * np, ROW(err, np), ROW(chi2, 1), ROW(neval, 1), ROW(model, npix), ws);
            } else {
                for (j = 0; j < np; j++) { p[(size_t)i * np + j] = NAN; if (err) err[(size_t)i * np + j] = NAN; }
                if (chi2) chi2[i] = NAN;
                if (neval) neval[i] = 0;
                if (model) for (j = 0; j < npix; j++) model[(size_t)i * npix + j] = NAN;
            }
            if (status) status[i] = s;
#pragma omp atomic
            fail += s == IODK_NOCOVER || s == IODK_NAN;
        }
        free(ws);
    }
    iodk_prep_free(&q);
    return fail;
}
