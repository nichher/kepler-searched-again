/* GPU driver of the shared kernel: one GPU thread fits one chunk with exactly the code of iodk_kernel.h, in double precision.
 * Build:  nvcc -O3 -fmad=false -shared -Xcompiler -fPIC -o libiodk_cuda.so iodk_cuda.cu
 * CPU compile of this same file (no GPU needed; used by CI and `make check-sync`):
 *         g++ -x c++ -DIODK_EMU -O2 -ffp-contract=off -fPIC -shared -o libiodk_emu.so iodk_cuda.cu
 * In the CPU compile the device memory calls become malloc/memcpy and the kernel launch becomes a loop over thread indices;
 * the per-thread function, the data layout and the batching are the ones the GPU runs. */
#include "iodk_host.h"
#include <stdio.h>
#ifdef IODK_EMU
#define IODK_DEV static
static int dev_alloc(void **p, size_t b) { *p = malloc(b ? b : 1); return *p ? 0 : -1; }
static void dev_free(void *p) { free(p); }
static int dev_up(void *d, const void *h, size_t b) { memcpy(d, h, b); return 0; }
static int dev_down(void *h, const void *d, size_t b) { memcpy(h, d, b); return 0; }
static size_t dev_free_bytes(void) { return (size_t)2 << 30; }
#else
#include <cuda_runtime.h>
#define IODK_DEV __device__ static
static int dev_alloc(void **p, size_t b) { return cudaMalloc(p, b ? b : 1) == cudaSuccess ? 0 : -1; }
static void dev_free(void *p) { cudaFree(p); }
static int dev_up(void *d, const void *h, size_t b) { return cudaMemcpy(d, h, b, cudaMemcpyHostToDevice) == cudaSuccess ? 0 : -1; }
static int dev_down(void *h, const void *d, size_t b) { return cudaMemcpy(h, d, b, cudaMemcpyDeviceToHost) == cudaSuccess ? 0 : -1; }
static size_t dev_free_bytes(void) { size_t f = 0, t = 0; cudaMemGetInfo(&f, &t); return f; }
#endif

typedef struct { /* device pointers of one batch; all per-chunk arrays are indexed from the batch start */
    iodk_cfg c;
    int n, ntem, has_ltab, has_prior;
    const double *awave, *flux, *sw, *twave, *ac, *tc, *ltab, *lo, *hi, *pm, *ps;
    const int *afirst, *an;
    const long *aoff;
    const unsigned char *vary;
    double *p, *err, *chi2, *model, *ws;
    int *neval, *status;
    long nws;
} iodk_batch;

IODK_DEV void iodk_thread(const iodk_batch *B, int i) { /* what one GPU thread does */
    const iodk_cfg *c = &B->c;
    int np = iodk_np(c), nk = iodk_nk(c), npix = c->npix, j, s = IODK_NAN;
    if (i >= B->n) return;
    if (B->an[i]) {
        iodk_chunk k;
        k.flux = B->flux + (size_t)i * npix; k.sw = B->sw + (size_t)i * npix;
        k.ax = B->awave + B->afirst[i]; k.ac = B->ac + B->aoff[i]; k.an = B->an[i];
        k.tx = B->twave + (size_t)i * B->ntem; k.tc = B->tc + (size_t)i * 4 * (B->ntem - 1); k.tn = B->ntem;
        k.ltab = B->has_ltab ? B->ltab + (size_t)i * nk : 0;
        k.lo = B->lo + (size_t)i * np; k.hi = B->hi + (size_t)i * np;
        k.pm = B->has_prior ? B->pm + (size_t)i * np : 0; k.ps = B->has_prior ? B->ps + (size_t)i * np : 0;
        k.vary = B->vary + (size_t)i * np;
        s = iodk_fit(c, &k, B->p + (size_t)i * np, B->err + (size_t)i * np, B->chi2 + i, B->neval + i, B->model + (size_t)i * npix,
                     B->ws + (size_t)i * B->nws);
    } else {
        double nan = sqrt(-1.0);
        for (j = 0; j < np; j++) { B->p[(size_t)i * np + j] = nan; B->err[(size_t)i * np + j] = nan; }
        B->chi2[i] = nan; B->neval[i] = 0;
        for (j = 0; j < npix; j++) B->model[(size_t)i * npix + j] = nan;
    }
    B->status[i] = s;
}

#ifndef IODK_EMU
__global__ void iodk_kernel_launch(iodk_batch B) { iodk_thread(&B, blockIdx.x * blockDim.x + threadIdx.x); }
#endif

extern "C" const char *iodk_backend(void) {
#ifdef IODK_EMU
    return "cuda-source-on-cpu";
#else
    return "cuda";
#endif
}
extern "C" int iodk_version(void) { return IODK_VERSION; }

#define UP(dst, src, type, count) do { void *d_ = 0; if (dev_alloc(&d_, sizeof(type) * (size_t)(count)) || ((src) && dev_up(d_, (src), sizeof(type) * (size_t)(count)))) { rc = -2; } dst = (type *)d_; held[nheld++] = d_; } while (0)

extern "C" int iodk_fit_many(const iodk_cfg *c, int n, const double *awave, const double *aflux, int natlas, const double *flux,
                             const double *sw, const double *twave, const double *tflux, int ntem, const double *window, const double *ltab,
                             double *p, const unsigned char *vary, const double *lo, const double *hi, const double *pm, const double *ps,
                             double *err, double *chi2, int *neval, int *status, double *model, int nth) {
    iodk_prep q;
    int np = iodk_np(c), nk = iodk_nk(c), npix = c->npix, fail = 0, rc = 0, i0, i;
    long nws = iodk_ws_size(c);
    (void)nth;
    if (c->pad < c->hw || npix < 4 || c->os < 2 || c->os % 2 || c->nlsf > IODK_MAXLSF) return -1;
    if (iodk_prepare(&q, n, awave, aflux, natlas, twave, tflux, ntem, window)) return -1;
#ifndef IODK_EMU
    cudaDeviceSetLimit(cudaLimitStackSize, 16384); /* the fit keeps a few small arrays on the thread stack */
#endif
    {
        /* bytes per chunk on the device: scratch + data + coefficients (atlas window bounded by 8192 knots; typical 800) */
        size_t per = sizeof(double) * ((size_t)nws + 3 * (size_t)npix + 5 * (size_t)ntem + 6 * (size_t)np + (size_t)nk + 4 * 1024 + 8) + np + 32;
        size_t fb = dev_free_bytes();
        int batch = (int)((double)fb * 0.7 / (double)per), ownerr = err == 0, ownchi = chi2 == 0, ownne = neval == 0, ownmod = model == 0;
        const double *dawave = 0;
        void *aheld = 0;
        if (batch < 1) batch = 1;
        if (batch > n) batch = n;
        if (dev_alloc(&aheld, sizeof(double) * (size_t)natlas) || dev_up(aheld, awave, sizeof(double) * (size_t)natlas)) rc = -2;
        dawave = (const double *)aheld;
        if (ownerr) err = (double *)malloc(sizeof(double) * (size_t)n * np);
        if (ownchi) chi2 = (double *)malloc(sizeof(double) * (size_t)n);
        if (ownne) neval = (int *)malloc(sizeof(int) * (size_t)n);
        if (ownmod) model = (double *)malloc(sizeof(double) * (size_t)n * npix);
        for (i0 = 0; i0 < n && !rc; i0 += batch) {
            int m = n - i0 < batch ? n - i0 : batch, nheld = 0;
            void *held[32];
            iodk_batch B;
            long *aoff = (long *)malloc(sizeof(long) * (size_t)m), a0 = q.aoff[i0], na = q.aoff[i0 + m] - a0;
            for (i = 0; i < m; i++) aoff[i] = q.aoff[i0 + i] - a0;
            memset(&B, 0, sizeof B);
            B.c = *c; B.n = m; B.ntem = ntem; B.nws = nws; B.awave = dawave; B.has_ltab = ltab != 0; B.has_prior = pm != 0 && ps != 0;
            UP(B.flux, flux + (size_t)i0 * npix, double, (size_t)m * npix);
            UP(B.sw, sw + (size_t)i0 * npix, double, (size_t)m * npix);
            UP(B.twave, twave + (size_t)i0 * ntem, double, (size_t)m * ntem);
            UP(B.tc, q.tc + (size_t)i0 * 4 * (ntem - 1), double, (size_t)m * 4 * (ntem - 1));
            UP(B.ac, q.ac + a0, double, na > 0 ? na : 1);
            UP(B.afirst, q.afirst + i0, int, m);
            UP(B.an, q.an + i0, int, m);
            UP(B.aoff, aoff, long, m);
            UP(B.ltab, ltab ? ltab + (size_t)i0 * nk : 0, double, ltab ? (size_t)m * nk : 1);
            UP(B.lo, lo + (size_t)i0 * np, double, (size_t)m * np);
            UP(B.hi, hi + (size_t)i0 * np, double, (size_t)m * np);
            UP(B.pm, B.has_prior ? pm + (size_t)i0 * np : 0, double, B.has_prior ? (size_t)m * np : 1);
            UP(B.ps, B.has_prior ? ps + (size_t)i0 * np : 0, double, B.has_prior ? (size_t)m * np : 1);
            UP(B.vary, vary + (size_t)i0 * np, unsigned char, (size_t)m * np);
            UP(B.p, p + (size_t)i0 * np, double, (size_t)m * np);
            UP(B.err, (const double *)0, double, (size_t)m * np);
            UP(B.chi2, (const double *)0, double, m);
            UP(B.model, (const double *)0, double, (size_t)m * npix);
            UP(B.neval, (const int *)0, int, m);
            UP(B.status, (const int *)0, int, m);
            UP(B.ws, (const double *)0, double, (size_t)m * nws);
            if (!rc) {
#ifdef IODK_EMU
                for (i = 0; i < m; i++) iodk_thread(&B, i);
#else
                iodk_kernel_launch<<<(m + 63) / 64, 64>>>(B);
                if (cudaDeviceSynchronize() != cudaSuccess) rc = -3;
#endif
            }
            if (!rc) {
                int *stt = (int *)malloc(sizeof(int) * (size_t)m);
                if (dev_down(p + (size_t)i0 * np, B.p, sizeof(double) * (size_t)m * np) || dev_down(err + (size_t)i0 * np, B.err, sizeof(double) * (size_t)m * np) ||
                    dev_down(chi2 + i0, B.chi2, sizeof(double) * (size_t)m) || dev_down(model + (size_t)i0 * npix, B.model, sizeof(double) * (size_t)m * npix) ||
                    dev_down(neval + i0, B.neval, sizeof(int) * (size_t)m) || dev_down(stt, B.status, sizeof(int) * (size_t)m)) rc = -4;
                for (i = 0; i < m && !rc; i++) {
                    if (status) status[i0 + i] = stt[i];
                    fail += stt[i] == IODK_NOCOVER || stt[i] == IODK_NAN;
                }
                free(stt);
            }
            for (i = 0; i < nheld; i++) dev_free(held[i]);
            free(aoff);
        }
        dev_free(aheld);
        if (ownerr) free(err);
        if (ownchi) free(chi2);
        if (ownne) free(neval);
        if (ownmod) free(model);
    }
    iodk_prep_free(&q);
    return rc ? rc : fail;
}
