/* See iodc.h. Model conventions after pyodine (MIT, see NOTICE); implementation written from scratch. */
#include "iodc.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#ifdef _OPENMP
#include <omp.h>
#endif

#define CLIGHT 299792458.0
#define LN2X4 2.77258872223978123768

/* exp(-y), y >= 0, branch-free so that the compiler vectorises it; accurate to ~2 ulp, 0 beyond y = 700 */
static inline double expm(double y) {
    double z = y < 700 ? -y : -700;
    double n = floor(z * 1.4426950408889634074 + 0.5);
    double r = (z - n * 6.93147180369123816490e-01) - n * 1.90821492927058770002e-10;
    double q = 1.0 / 6227020800.0;
    q = q * r + 1.0 / 479001600; q = q * r + 1.0 / 39916800; q = q * r + 1.0 / 3628800; q = q * r + 1.0 / 362880;
    q = q * r + 1.0 / 40320; q = q * r + 1.0 / 5040; q = q * r + 1.0 / 720; q = q * r + 1.0 / 120;
    q = q * r + 1.0 / 24; q = q * r + 1.0 / 6; q = q * r + 0.5; q = q * r + 1; q = q * r + 1;
    union { long long i; double d; } u;
    u.i = ((long long)(int)n + 1023) << 52;
    return y < 700 ? q * u.d : 0;
}

/* ---------- not-a-knot cubic spline in piecewise-polynomial form ---------- */
/* c is [4][n-1]: s(x) = c0 + d*(c1 + d*(c2 + d*c3)), d = x - x_i. work needs 3n. */
static int spline_build(int n, const double *x, const double *y, double *c, double *work) {
    if (n < 4) return -1;
    double *a = work, *b = work + n, *m = work + 2 * n; /* m: second derivatives / 2 -> "c2" */
    double *c0 = c, *c1 = c + (n - 1), *c2 = c + 2 * (n - 1), *c3 = c + 3 * (n - 1);
    /* unknown m_i for i = 1..n-2, with the not-a-knot relations substituted at both ends */
    double h0 = x[1] - x[0], h1 = x[2] - x[1];
    double hl = x[n - 1] - x[n - 2], hk = x[n - 2] - x[n - 3];
    /* row i: h_{i-1} m_{i-1} + 2(h_{i-1}+h_i) m_i + h_i m_{i+1} = 3(slope_i - slope_{i-1}) */
    double prev_b = 0, prev_a = 0;
    for (int i = 1; i <= n - 2; i++) {
        double hm = x[i] - x[i - 1], hp = x[i + 1] - x[i];
        double low = hm, dia = 2 * (hm + hp), up = hp;
        double rhs = 3 * ((y[i + 1] - y[i]) / hp - (y[i] - y[i - 1]) / hm);
        if (i == 1) { /* m0 = (1+h0/h1) m1 - (h0/h1) m2 */
            dia += hm * (1 + h0 / h1);
            up -= hm * h0 / h1;
            low = 0;
        }
        if (i == n - 2) { /* m_{n-1} = (1+hl/hk) m_{n-2} - (hl/hk) m_{n-3} */
            dia += hp * (1 + hl / hk);
            low -= hp * hl / hk;
            up = 0;
        }
        double den = dia - low * prev_a;
        prev_a = a[i] = up / den;
        prev_b = b[i] = (rhs - low * prev_b) / den;
    }
    m[n - 2] = b[n - 2];
    for (int i = n - 3; i >= 1; i--) m[i] = b[i] - a[i] * m[i + 1];
    m[0] = (1 + h0 / h1) * m[1] - (h0 / h1) * m[2];
    m[n - 1] = (1 + hl / hk) * m[n - 2] - (hl / hk) * m[n - 3];
    for (int i = 0; i < n - 1; i++) {
        double h = x[i + 1] - x[i];
        c0[i] = y[i];
        c1[i] = (y[i + 1] - y[i]) / h - h * (2 * m[i] + m[i + 1]) / 3;
        c2[i] = m[i];
        c3[i] = (m[i + 1] - m[i]) / (3 * h);
    }
    return 0;
}

static int bracket(int n, const double *x, double v) { /* last i with x[i] <= v, clamped to 0..n-2 */
    int lo = 0, hi = n - 1;
    while (hi - lo > 1) {
        int mid = (lo + hi) / 2;
        if (x[mid] <= v) lo = mid; else hi = mid;
    }
    return lo;
}

/* evaluate at ascending points; ends extrapolate with the end polynomials (hold=0) or stay constant */
static void spline_eval(int n, const double *x, const double *c, int m, const double *restrict v, double *restrict s,
                        double *restrict ds, int hold) {
    const double *c0 = c, *c1 = c + (n - 1), *c2 = c + 2 * (n - 1), *c3 = c + 3 * (n - 1);
    int ix[m], i = bracket(n, x, v[0]);
    double a = hold ? x[0] : -INFINITY, b = hold ? x[n - 1] : INFINITY;
    for (int j = 0; j < m; j++) {
        while (i < n - 2 && x[i + 1] <= v[j]) i++;
        ix[j] = i;
    }
#pragma omp simd
    for (int j = 0; j < m; j++) {
        double q = v[j] < a ? a : v[j] > b ? b : v[j];
        int k = ix[j];
        double d = q - x[k], e1 = c1[k], e2 = c2[k], e3 = c3[k];
        s[j] = c0[k] + d * (e1 + d * (e2 + d * e3));
        ds[j] = q == v[j] ? e1 + d * (2 * e2 + d * 3 * e3) : 0;
    }
}

/* ---------- line-spread functions ---------- */
/* L[nk], dL[nlsf][nk] (may be NULL); nk = 2*halfwidth*osample + 1 */
static int lsf_recentred(int nk, const double *x, int ng, const double *g0, const double *gx, /* [ng][nk] at x and x+off */
                         const double *dfx, int central, const double *y1,
                         const double *k0, const double *k1, /* d(clipped)/d(raw) at both passes */
                         double sy0, double off, double *L, double *dL) {
    double sy = 0;
    for (int j = 0; j < nk; j++) sy += y1[j];
    if (!(sy > 0)) return -1;
    for (int j = 0; j < nk; j++) L[j] = y1[j] / sy;
    if (!dL) return 0;
    int q = 0;
    for (int g = 0; g < ng; g++) {
        if (g == central) continue;
        const double *a = g0 + (size_t)g * nk, *b = gx + (size_t)g * nk;
        double num = 0, den = 0, sd = 0, *d = dL + (size_t)q * nk;
#pragma omp simd reduction(+ : num, den)
        for (int j = 0; j < nk; j++)
            num += k0[j] * x[j] * a[j], den += k0[j] * a[j];
        double doff = (num - off * den) / sy0;
#pragma omp simd reduction(+ : sd)
        for (int j = 0; j < nk; j++) {
            d[j] = k1[j] * (b[j] + dfx[j] * doff);
            sd += d[j];
        }
        for (int j = 0; j < nk; j++) d[j] = (d[j] - L[j] * sd) / sy;
        q++;
    }
    return 0;
}

static void mg_eval(int nk, const double *restrict x, double shift, double isig, double *restrict G) {
#pragma omp simd
    for (int j = 0; j < nk; j++) {
        double u = (x[j] + shift) * isig;
        G[j] = expm(0.5 * u * u);
    }
}

/* mg0: Gaussians of LSF_MULTIGAUSS at zero offset, [ngauss][nk], or NULL to compute them here */
static int lsf_core(const iodc_cfg *c, const double *p, const double *tab, const double *mg0, double *L, double *dL) {
    int os = c->osample, nk = 2 * c->halfwidth * os + 1;
    double x[nk];
    for (int j = 0; j < nk; j++) x[j] = (double)(j - c->halfwidth * os) / os;
    if (c->lsf_kind == LSF_TABLE) {
        if (!tab) return -1;
        memcpy(L, tab, nk * sizeof(double));
        for (int k = 0; k < c->nlsf; k++)
            for (int j = 0; j < nk; j++) L[j] += p[k] * tab[(size_t)(k + 1) * nk + j];
        if (dL) memcpy(dL, tab + nk, (size_t)c->nlsf * nk * sizeof(double));
        return 0;
    }
    if (c->lsf_kind == LSF_GAUSS) {
        double w = p[0], s = 0, sd = 0;
        if (!(w > 0)) return -1;
        for (int j = 0; j < nk; j++) s += L[j] = exp(-LN2X4 * x[j] * x[j] / (w * w));
        for (int j = 0; j < nk; j++) L[j] /= s;
        if (dL) {
            for (int j = 0; j < nk; j++) sd += dL[j] = L[j] * 2 * LN2X4 * x[j] * x[j] / (w * w * w);
            for (int j = 0; j < nk; j++) dL[j] -= L[j] * sd;
        }
        return 0;
    }
    /* recentred kinds: y(x) = sum_g amp_g G_g(x), negative values clipped */
    int herm = c->lsf_kind == LSF_HERMITE;
    int ng = herm ? c->nlsf + 1 : c->ngauss; /* hermite: g=0 is "1" (fixed), g=1 stands for sigma, g>=2 are h3.. */
    int cen = herm ? 0 : c->central;
    double g0[ng * nk], g1[ng * nk], amp[ng], y0[nk], y1[nk], k0[nk], k1[nk], df[nk], e2 = c->soft * c->soft;
    if (herm) {
        if (!(p[0] > 0)) return -1;
    } else
        for (int g = 0, q = 0; g < ng; g++) amp[g] = g == cen ? 1.0 : p[q++];
    double off = 0, sy0 = 0;
    for (int pass = 0; pass < 2; pass++) {
        double *y = pass ? y1 : y0, *G = pass ? g1 : g0;
        memset(y, 0, nk * sizeof(double));
        if (pass) memset(df, 0, sizeof df);
        if (herm) {
            double s = p[0];
            for (int j = 0; j < nk; j++) {
                double u = (x[j] + off) / s, e = exp(-0.5 * u * u);
                double He[IODC_MAXLSF + 4];
                He[0] = 1; He[1] = u;
                for (int n = 2; n < c->nlsf + 3; n++) He[n] = u * He[n - 1] - (n - 1) * He[n - 2];
                double poly = 1, dpoly = 0; /* p[k], k>=1 multiplies He_{k+2} */
                for (int k = 1; k < c->nlsf; k++) {
                    poly += p[k] * He[k + 2];
                    dpoly += p[k] * (k + 2) * He[k + 1];
                    G[(size_t)(k + 1) * nk + j] = e * He[k + 2];
                }
                G[j] = e;
                double dfdu = e * (dpoly - u * poly);
                G[(size_t)nk + j] = -dfdu * u / s; /* d/dsigma */
                y[j] = e * poly;
                if (pass) df[j] = dfdu / s;
            }
        } else {
            for (int g = 0; g < ng; g++) {
                double *Gg = G + (size_t)g * nk, a = amp[g], is = 1 / c->gsig[g], sh = off - c->gpos[g];
                if (!pass) {
                    if (mg0) memcpy(Gg, mg0 + (size_t)g * nk, nk * sizeof(double));
                    else mg_eval(nk, x, sh, is, Gg);
                    for (int j = 0; j < nk; j++) y[j] += a * Gg[j];
                } else {
                    mg_eval(nk, x, sh, is, Gg);
                    for (int j = 0; j < nk; j++) y[j] += a * Gg[j], df[j] -= a * Gg[j] * (x[j] + sh) * is * is;
                }
            }
        }
        double sxy = 0, sy = 0;
        for (int j = 0; j < nk; j++) {
            if (e2 > 0) {
                double h = sqrt(y[j] * y[j] + e2);
                (pass ? k1 : k0)[j] = 0.5 * (1 + y[j] / h);
                y[j] = 0.5 * (y[j] + h);
            } else {
                (pass ? k1 : k0)[j] = y[j] > 0;
                if (y[j] < 0) y[j] = 0;
            }
            sxy += x[j] * y[j], sy += y[j];
        }
        if (!pass) {
            if (!(sy > 0)) return -1;
            off = sxy / sy, sy0 = sy;
        }
    }
    return lsf_recentred(nk, x, ng, g0, g1, df, cen, y1, k0, k1, sy0, off, L, dL);
}

int iodc_lsf(const iodc_cfg *c, const double *p, const double *tab, double *L, double *dL) {
    return lsf_core(c, p, tab, NULL, L, dL);
}

/* ---------- forward model ---------- */
/* Wavelength grid with plain (unfused) arithmetic. The deconvolved template is extrapolated by up to a pixel at the
 * chunk ends in pyodine's convention, and there a one-ulp wavelength change is amplified to ~1e-9 of the model, so
 * the rounding has to be the same as numpy's. */
__attribute__((noinline, optimize("fp-contract=off"))) static void wave_grid(int n, const double *x, const double *p,
                                                                             double *lam) {
    if (p[P_W2] == 0)
        for (int j = 0; j < n; j++) lam[j] = p[P_W0] + p[P_W1] * x[j];
    else
        for (int j = 0; j < n; j++) lam[j] = p[P_W0] + x[j] * (p[P_W1] + x[j] * p[P_W2]);
}

typedef struct {
    double *buf;                       /* one block for everything below */
    int nk8, nfp;                      /* padded lengths */
    int nf, nk, mar;                   /* fine samples, LSF samples, margin */
    double *x, *lam, *q, *I, *dI, *T, *dT, *S, *Sb, *L, *dL, *R, *Rd, *Bq, *FI, *FT, *cont, *conv, *mg0;
    double *tc, *ac, *work;            /* template and atlas spline coefficients */
    int tn, afirst, alast, frozen;     /* atlas window */
    double tmean, amean, D, dD, wlo, whi;
} wspace;

static int ws_alloc(wspace *w, const iodc_cfg *c, const iodc_chunk *k) {
    int os = c->osample;
    w->nk = 2 * c->halfwidth * os + 1;
    w->mar = os / 2;
    w->nf = (k->npix + 2 * k->pad - 1) * os + 1 + 2 * w->mar;
    w->nk8 = (w->nk + 7) / 8 * 8;
    w->nfp = (w->nf + 15) / 8 * 8;
    int nf = w->nfp, nk = w->nk8, nl = c->nlsf > 0 ? c->nlsf : 1;
    size_t natl = 8192, nt = k->ntem > 4 ? k->ntem : 4;
    size_t need = (size_t)nf * 20 + (size_t)nl * nk + 2 * (size_t)k->npix + (size_t)nk * (c->ngauss + 2) + (size_t)nl * nk + 4 * nt + 4 * natl + 3 * (natl + nt) + 64;
    w->buf = aligned_alloc(64, (need * sizeof(double) + 63) / 64 * 64);
    if (!w->buf) return -1;
    memset(w->buf, 0, (need * sizeof(double) + 63) / 64 * 64);
    double *b = w->buf;
    w->x = b; b += nf; w->lam = b; b += nf; w->q = b; b += nf;
    w->I = b; b += nf; w->dI = b; b += nf; w->T = b; b += nf; w->dT = b; b += nf;
    w->S = b; b += nf; w->Sb = b; b += nf; w->Bq = b; b += 6 * (size_t)nf; w->Rd = b; b += (size_t)nl * nk;
    w->L = b; b += nk; w->R = b; b += nk; w->dL = b; b += (size_t)nl * nk;
    w->FI = b; b += nf; w->FT = b; b += nf; w->cont = b; b += k->npix; w->conv = b; b += k->npix;
    w->mg0 = b; b += (size_t)nk * c->ngauss;
    if (c->lsf_kind == LSF_MULTIGAUSS) {
        double xk[nk];
        for (int j = 0; j < nk; j++) xk[j] = (double)(j - c->halfwidth * os) / os;
        for (int g = 0; g < c->ngauss; g++) mg_eval(w->nk, xk, -c->gpos[g], 1 / c->gsig[g], w->mg0 + (size_t)g * w->nk);
    }
    w->tc = b; b += 4 * nt; w->ac = b; b += 4 * natl; w->work = b;
    nf = w->nf;
    int half = (k->npix + 2 * k->pad) / 2;
    for (int j = 0; j < nf; j++) w->x[j] = (double)(j - w->mar) / os - half;
    w->afirst = w->alast = -1;
    w->frozen = 0;
    w->wlo = k->wlo, w->whi = k->whi;
    if (k->ntem) {
        double s = 0;
        for (int i = 0; i < k->ntem; i++) s += k->tflux[i];
        w->tmean = s / k->ntem;
        if (spline_build(k->ntem, k->twave, k->tflux, w->tc, w->work)) return -1;
        for (int i = 0; i < 4 * (k->ntem - 1); i++) w->tc[i] /= w->tmean;
    }
    return 0;
}

static int atlas_window(const iodc_cfg *c, wspace *w, double a, double b) {
    const double *aw = c->awave;
    if (w->frozen) return a < aw[w->afirst] || b > aw[w->alast] ? -1 : 0;
    int n = c->natlas;
    if (!(a < b) || b < aw[0] || a > aw[n - 1]) return -1;
    int first, last;
    if (c->compat) { /* pyodine's window: samples enclosing [a,b] */
        first = a >= aw[0] ? bracket(n, aw, a) : 0;
        int j = b <= aw[n - 1] ? bracket(n, aw, b) : n - 1;
        last = (j < n - 1 && aw[j] < b) ? j + 1 : j;
        if (j == n - 2 && aw[n - 1] <= b) last = n - 1;
    } else { /* frozen window with room for the fit to move */
        if (a < aw[0] || b > aw[n - 1]) return -1;
        if (w->whi > 0) a = w->wlo, b = w->whi;
        first = bracket(n, aw, a - 0.15); /* +-0.15 A is 8 km/s: ample for the wavelength solution to move */
        last = bracket(n, aw, b + 0.15) + 1;
        w->frozen = 1;
    }
    if (first == w->afirst && last == w->alast) return 0;
    int m = last - first + 1;
    if (m > 8192 || m < 4) return -1;
    double s = 0;
    for (int i = first; i <= last; i++) s += c->aflux[i];
    w->amean = s / m;
    if (spline_build(m, aw + first, c->aflux + first, w->ac, w->work)) return -1;
    for (int i = 0; i < 4 * (m - 1); i++) w->ac[i] /= w->amean;
    w->afirst = first, w->alast = last;
    return 0;
}

/* pyodine's pixel integration, operation by operation (compat mode only): convolve on the fine grid, then average
 * os linear interpolations per pixel at sub-pixel wavelengths. Algebraically this equals pixbin() followed by the
 * dot product used below; the rounding differs, which matters only where the model passes through zero. */
__attribute__((noinline, optimize("fp-contract=off"))) static int rebin_compat(int os, int nf, int nk, const double *S,
        const double *L, const double *lam, int n, int pad, double *out) {
    double conv[nf], wn[n], dw[n];
    int h = nk / 2;
    for (int j = 0; j < nf; j++) {
        double s = 0;
        for (int k = 0; k < nk; k++) {
            int q = j + h - k;
            if (q >= 0 && q < nf) s += S[q] * L[k];
        }
        conv[j] = s;
    }
    for (int i = 0; i < n; i++) wn[i] = lam[(pad + i) * os];
    for (int i = 1; i < n - 1; i++) dw[i] = 0.5 * (wn[i + 1] - wn[i - 1]);
    dw[0] = 2.0 * dw[1] - dw[2];
    dw[n - 1] = 2.0 * dw[n - 2] - dw[n - 3];
    int j = 0;
    for (int i = 0; i < n; i++) {
        double s = 0;
        for (int k = 0; k < os; k++) {
            double w = wn[i] + dw[i] * ((double)(2 * k + 1) / (2 * os) - 0.5);
            while (j < nf - 2 && lam[j + 1] <= w) j++;
            while (j > 0 && lam[j] > w) j--;
            double slope = (conv[j + 1] - conv[j]) / (lam[j + 1] - lam[j]);
            s += slope * (w - lam[j]) + conv[j];
        }
        out[i] = s / os;
    }
    return 0;
}

/* pixel-bin src on the fine grid (trapezoid over one pixel), into Sb with zero margins handled by caller */
static void pixbin(const wspace *w, int os, const double *restrict src, double *restrict out) {
    int h = os / 2, nf = w->nf;
    double f = 1.0 / os;
    memset(out, 0, nf * sizeof(double));
    if (os == 4) {
#pragma omp simd
        for (int j = 2; j < nf - 2; j++) out[j] = 0.25 * (0.5 * (src[j - 2] + src[j + 2]) + src[j - 1] + src[j] + src[j + 1]);
        return;
    }
    for (int j = h; j < nf - h; j++) {
        double s = 0.5 * (src[j - h] + src[j + h]);
        for (int i = 1 - h; i < h; i++) s += src[j + i];
        out[j] = s * f;
    }
}

static inline double dot(int n, const double *restrict a, const double *restrict b) {
    double s = 0;
#pragma omp simd reduction(+ : s)
    for (int i = 0; i < n; i++) s += a[i] * b[i];
    return s;
}

/* out[q][i] = sum_j src[q][i*os + j] * ker[q][j] for nq pairs at once; every ker is padded with zeros to nk8 = 8*blocks.
 * Several accumulators run side by side, which keeps both FMA units busy. */
typedef double v8d __attribute__((vector_size(64), aligned(8), may_alias));
static void corr_many(int nq, int n, int os, int nk8, const double *const *src, const double *const *ker, double *const *out) {
    for (int q0 = 0; q0 < nq; q0 += 5) {
        int m = nq - q0 < 5 ? nq - q0 : 5;
        const double *s[5], *k[5];
        for (int q = 0; q < 5; q++) s[q] = src[q0 + (q < m ? q : 0)], k[q] = ker[q0 + (q < m ? q : 0)];
        int i = 0;
        for (; i + 1 < n; i += 2) {
            v8d a0 = {0}, a1 = {0}, a2 = {0}, a3 = {0}, a4 = {0}, b0 = {0}, b1 = {0}, b2 = {0}, b3 = {0}, b4 = {0};
            int o = i * os, p = o + os;
#define STEP(z) { v8d kk = *(const v8d *)(k[z] + j); a##z += *(const v8d *)(s[z] + o + j) * kk; b##z += *(const v8d *)(s[z] + p + j) * kk; }
            for (int j = 0; j < nk8; j += 8) { STEP(0) STEP(1) STEP(2) STEP(3) STEP(4) }
#undef STEP
            v8d *A[5] = {&a0, &a1, &a2, &a3, &a4}, *B[5] = {&b0, &b1, &b2, &b3, &b4};
            for (int q = 0; q < m; q++) {
                v8d a = *A[q], b = *B[q];
                out[q0 + q][i] = ((a[0] + a[1]) + (a[2] + a[3])) + ((a[4] + a[5]) + (a[6] + a[7]));
                out[q0 + q][i + 1] = ((b[0] + b[1]) + (b[2] + b[3])) + ((b[4] + b[5]) + (b[6] + b[7]));
            }
        }
        for (; i < n; i++)
            for (int q = 0; q < m; q++) out[q0 + q][i] = dot(nk8, s[q] + i * os, k[q]);
    }
}

static int fill_model(const iodc_cfg *c, const iodc_chunk *k, wspace *w, const double *p, double *model) {
    int os = c->osample, nf = w->nf, nk = w->nk, n = k->npix, mar = w->mar;
    int lo = c->compat ? mar : 0, hi = c->compat ? nf - mar : nf; /* compat: zeros beyond the padded chunk */
    wave_grid(nf, w->x, p, w->lam);
    if (!(w->lam[lo] < w->lam[hi - 1])) return IODC_NAN;
    if (atlas_window(c, w, w->lam[lo], w->lam[hi - 1])) return IODC_NOCOVER;
    spline_eval(w->alast - w->afirst + 1, c->awave + w->afirst, w->ac, hi - lo, w->lam + lo, w->I + lo, w->dI + lo, 0);
    double beta = p[P_VEL] / CLIGHT;
    if (!(fabs(beta) < 0.5)) return IODC_NAN;
    double D = w->D = sqrt((1 + beta) / (1 - beta));
    w->dD = D / ((1 - beta) * (1 + beta)) / CLIGHT;
    if (k->ntem) {
        for (int j = 0; j < nf; j++) w->q[j] = w->lam[j] / D;
        spline_eval(k->ntem, k->twave, w->tc, hi - lo, w->q + lo, w->T + lo, w->dT + lo, c->hold);
    } else
        for (int j = 0; j < nf; j++) w->T[j] = 1, w->dT[j] = 0;
    if (lsf_core(c, p + P_LSF, k->lsftab, c->lsf_kind == LSF_MULTIGAUSS ? w->mg0 : NULL, w->L, w->dL)) return IODC_NAN;
    for (int j = 0; j < nk; j++) w->R[j] = w->L[nk - 1 - j];
    double id = p[P_IOD], td = p[P_TEM];
    memset(w->S, 0, nf * sizeof(double));
    for (int j = lo; j < hi; j++) {
        w->FI[j] = id * (w->I[j] - 1) + 1;
        w->FT[j] = td * (w->T[j] - 1) + 1;
        w->S[j] = w->FI[j] * w->FT[j];
    }
    double cm[n];
    if (c->compat) rebin_compat(os, hi - lo, nk, w->S + lo, w->L, w->lam + lo, n, k->pad, cm);
    pixbin(w, os, w->S, w->Sb);
    int base = mar + k->pad * os - c->halfwidth * os; /* first fine sample under pixel 0's LSF */
    double x0 = -(double)(n / 2);
    if (c->compat)
        memcpy(w->conv, cm, n * sizeof(double));
    else {
        const double *src = w->Sb + base, *ker = w->R;
        corr_many(1, n, os, w->nk8, &src, &ker, &w->conv);
    }
    for (int i = 0; i < n; i++) {
        double xp = x0 + i;
        w->cont[i] = p[P_C0] + xp * (p[P_C1] + xp * p[P_C2]);
        model[i] = w->conv[i] * w->cont[i];
    }
    return IODC_OK;
}

/* derivatives at the point last given to fill_model(); J is [np][npix]; only columns with vary[] are filled */
static void fill_jac(const iodc_cfg *c, const iodc_chunk *k, wspace *w, const double *p, const unsigned char *vary, double *J) {
    int os = c->osample, nf = w->nf, nk = w->nk, n = k->npix, mar = w->mar;
    int lo = c->compat ? mar : 0, hi = c->compat ? nf - mar : nf;
    int base = mar + k->pad * os - c->halfwidth * os;
    double x0 = -(double)(n / 2), id = p[P_IOD], td = p[P_TEM], D = w->D;
    const double *restrict I = w->I, *restrict T = w->T, *restrict dI = w->dI, *restrict dT = w->dT, *restrict lam = w->lam,
                 *restrict x = w->x, *restrict FI = w->FI, *restrict FT = w->FT;
    const double *src[IODC_MAXP], *ker[IODC_MAXP];
    double *out[IODC_MAXP], *restrict S = w->S;
    int nq = 0;
    for (int g = 0; g < c->nlsf; g++) { /* these use the binned model spectrum left by fill_model */
        if (!vary[P_LSF + g]) continue;
        const double *d = w->dL + (size_t)g * nk;
        double *r = w->Rd + (size_t)g * w->nk8;
        for (int j = 0; j < nk; j++) r[j] = d[nk - 1 - j];
        src[nq] = w->Sb + base, ker[nq] = r, out[nq++] = J + (size_t)(P_LSF + g) * n;
    }
    for (int i = 0; i < n; i++) {
        double xp = x0 + i;
        J[(size_t)P_C0 * n + i] = w->conv[i];
        J[(size_t)P_C1 * n + i] = w->conv[i] * xp;
        J[(size_t)P_C2 * n + i] = w->conv[i] * xp * xp;
    }
    for (int q = P_VEL; q <= P_W2; q++) {
        if (!vary[q]) continue;
        double f = -td * w->dD / (D * D), h = td / D;
        switch (q) {
        case P_VEL: for (int j = lo; j < hi; j++) S[j] = f * FI[j] * dT[j] * lam[j]; break;
        case P_TEM: for (int j = lo; j < hi; j++) S[j] = FI[j] * (T[j] - 1); break;
        case P_IOD: for (int j = lo; j < hi; j++) S[j] = FT[j] * (I[j] - 1); break;
        case P_W0: for (int j = lo; j < hi; j++) S[j] = id * dI[j] * FT[j] + h * FI[j] * dT[j]; break;
        case P_W1: for (int j = lo; j < hi; j++) S[j] = x[j] * (id * dI[j] * FT[j] + h * FI[j] * dT[j]); break;
        case P_W2: for (int j = lo; j < hi; j++) S[j] = x[j] * x[j] * (id * dI[j] * FT[j] + h * FI[j] * dT[j]); break;
        }
        double *B = w->Bq + (size_t)q * w->nfp;
        pixbin(w, os, S, B);
        src[nq] = B + base, ker[nq] = w->R, out[nq++] = J + (size_t)q * n;
    }
    corr_many(nq, n, os, w->nk8, src, ker, out);
    for (int q = 0; q < nq; q++)
        for (int i = 0; i < n; i++) out[q][i] *= w->cont[i];
}

int iodc_eval(const iodc_cfg *c, const iodc_chunk *k, const double *p, double *model, double *jac) {
    wspace w;
    int np = P_LSF + c->nlsf, n = k->npix;
    if (ws_alloc(&w, c, k)) return IODC_NAN;
    int s = fill_model(c, k, &w, p, model);
    if (!s && jac) {
        double *J = malloc((size_t)np * n * sizeof(double));
        unsigned char v[IODC_MAXP];
        memset(v, 1, sizeof v);
        fill_jac(c, k, &w, p, v, J);
        for (int i = 0; i < n; i++)
            for (int j = 0; j < np; j++) jac[(size_t)i * np + j] = J[(size_t)j * n + i];
        free(J);
    }
    free(w.buf);
    return s;
}

/* ---------- Levenberg-Marquardt with box bounds and Gaussian priors ---------- */
static int cholesky(int n, double *A) { /* lower, in place, row-major n x n */
    for (int j = 0; j < n; j++) {
        double d = A[j * n + j];
        for (int k = 0; k < j; k++) d -= A[j * n + k] * A[j * n + k];
        if (!(d > 0)) return -1;
        d = sqrt(d);
        A[j * n + j] = d;
        for (int i = j + 1; i < n; i++) {
            double s = A[i * n + j];
            for (int k = 0; k < j; k++) s -= A[i * n + k] * A[j * n + k];
            A[i * n + j] = s / d;
        }
    }
    return 0;
}
static void chol_solve(int n, const double *A, double *b) {
    for (int i = 0; i < n; i++) {
        for (int k = 0; k < i; k++) b[i] -= A[i * n + k] * b[k];
        b[i] /= A[i * n + i];
    }
    for (int i = n - 1; i >= 0; i--) {
        for (int k = i + 1; k < n; k++) b[i] -= A[k * n + i] * b[k];
        b[i] /= A[i * n + i];
    }
}

static double cost(const iodc_chunk *k, int np, const double *m, const double *p, const double *pm, const double *ps) {
    double s = 0;
    for (int i = 0; i < k->npix; i++) {
        double r = (m[i] - k->flux[i]) * k->sw[i];
        s += r * r;
    }
    if (ps)
        for (int j = 0; j < np; j++) {
            double r = (p[j] - pm[j]) * ps[j];
            s += r * r;
        }
    return s;
}

int iodc_fit(const iodc_cfg *c, const iodc_chunk *k, const iodc_opt *o, double *p, const unsigned char *vary,
             const double *lo, const double *hi, const double *pm, const double *ps, double *err, double *cov,
             double *chi2, int *neval, double *model) {
    int np = P_LSF + c->nlsf, n = k->npix, nv = 0, idx[IODC_MAXP], st = IODC_MAXIT, ne = 0;
    for (int j = 0; j < np; j++) {
        if (vary[j]) idx[nv++] = j;
        if (lo && p[j] < lo[j]) p[j] = lo[j];
        if (hi && p[j] > hi[j]) p[j] = hi[j];
    }
    wspace w;
    if (ws_alloc(&w, c, k)) return IODC_NAN;
    double *J = malloc(((size_t)n * np + 3 * (size_t)n) * sizeof(double));
    double *m0 = J + (size_t)n * np, *m1 = m0 + n, *res = m1 + n;
    double H[IODC_MAXP * IODC_MAXP], A[IODC_MAXP * IODC_MAXP], g[IODC_MAXP], d[IODC_MAXP], t[IODC_MAXP], sc[IODC_MAXP] = {0};
    double lam = o->lam0 > 0 ? o->lam0 : 1e-3, nu = 2, f0;
    int bad = fill_model(c, k, &w, p, m0);
    if (!bad) fill_jac(c, k, &w, p, vary, J);
    ne++;
    f0 = bad ? NAN : cost(k, np, m0, p, pm, ps);
    if (bad || !isfinite(f0)) {
        st = bad ? bad : IODC_NAN;
        goto done;
    }
    int small = 0;
    for (int it = 0; it <= o->maxiter; it++) {
        memset(H, 0, sizeof(double) * nv * nv);
        memset(g, 0, sizeof(double) * nv);
        for (int i = 0; i < n; i++) res[i] = (m0[i] - k->flux[i]) * k->sw[i];
        for (int a = 0; a < nv; a++) {
            double *ja = J + (size_t)idx[a] * n;
            for (int i = 0; i < n; i++) ja[i] *= k->sw[i];
            g[a] = dot(n, ja, res);
            for (int b = 0; b <= a; b++) H[a * nv + b] = dot(n, ja, J + (size_t)idx[b] * n);
        }
        if (ps)
            for (int a = 0; a < nv; a++) {
                double q = ps[idx[a]];
                H[a * nv + a] += q * q;
                g[a] += q * q * (p[idx[a]] - pm[idx[a]]);
            }
        for (int a = 0; a < nv; a++)
            if (H[a * nv + a] > sc[a]) sc[a] = H[a * nv + a];
        if (small >= 2) { st = IODC_OK; break; }
        if (it == o->maxiter) break;
        int accepted = 0;
        for (int tries = 0; tries < 40; tries++) {
            /* parameters sitting on a bound with the gradient pointing outwards are held */
            int act[IODC_MAXP], na = 0;
            for (int a = 0; a < nv; a++) {
                int j = idx[a];
                if (lo && p[j] <= lo[j] && g[a] > 0) continue;
                if (hi && p[j] >= hi[j] && g[a] < 0) continue;
                act[na++] = a;
            }
            /* damped step; a parameter that would cross a bound is put on it and the others are solved again */
            double fix[IODC_MAXP];
            unsigned char atb[IODC_MAXP] = {0};
            int solved = 0;
            for (int pass = 0; pass < IODC_MAXP; pass++) {
                int fr[IODC_MAXP], nf = 0, hit = 0;
                for (int a = 0; a < na; a++) if (!atb[a]) fr[nf++] = a;
                solved = 1;
                if (!nf) break;
                for (int a = 0; a < nf; a++) {
                    int ra = act[fr[a]];
                    double rhs = -g[ra];
                    for (int b = 0; b < na; b++) if (atb[b]) {
                        int rb = act[b];
                        rhs -= (ra > rb ? H[ra * nv + rb] : H[rb * nv + ra]) * fix[b];
                    }
                    t[a] = rhs;
                    for (int b = 0; b <= a; b++) A[a * nf + b] = H[ra * nv + act[fr[b]]];
                    A[a * nf + a] += lam * sc[ra] + 1e-300;
                }
                if (cholesky(nf, A)) { solved = 0; break; }
                chol_solve(nf, A, t);
                for (int a = 0; a < nf; a++) {
                    int j = idx[act[fr[a]]];
                    d[fr[a]] = t[a];
                    if (lo && p[j] + t[a] < lo[j]) atb[fr[a]] = hit = 1, fix[fr[a]] = lo[j] - p[j];
                    if (hi && p[j] + t[a] > hi[j]) atb[fr[a]] = hit = 1, fix[fr[a]] = hi[j] - p[j];
                }
                if (!hit) break;
            }
            for (int a = 0; a < na; a++) if (atb[a]) d[a] = fix[a];
            if (!solved) { lam = lam > 1e-12 ? lam * 10 : 1e-12; if (lam > 1e12) break; continue; }
            memcpy(t, p, np * sizeof(double));
            double step = 0;
            int nanstep = 0;
            for (int a = 0; a < na; a++) {
                int j = idx[act[a]];
                double v = p[j] + d[a];
                if (!isfinite(v)) nanstep = 1;
                if (lo && v < lo[j]) v = lo[j];
                if (hi && v > hi[j]) v = hi[j];
                t[j] = v;
                double u = (v - p[j]) * sqrt(sc[act[a]]);
                step += u * u;
            }
            double f1 = NAN;
            if (!nanstep && !fill_model(c, k, &w, t, m1)) f1 = cost(k, np, m1, t, pm, ps);
            ne++;
            if (isfinite(f1) && f1 <= f0) {
                /* gain ratio for the damping update */
                double pred = 0;
                for (int a = 0; a < na; a++) {
                    double da = t[idx[act[a]]] - p[idx[act[a]]], h = 0;
                    for (int b = 0; b < na; b++) {
                        int r = act[a] > act[b] ? act[a] : act[b], s = act[a] > act[b] ? act[b] : act[a];
                        h += H[r * nv + s] * (t[idx[act[b]]] - p[idx[act[b]]]);
                    }
                    pred -= da * (2 * g[act[a]] + h);
                }
                double rho = pred > 0 ? (f0 - f1) / pred : 0.5, z = 2 * rho - 1;
                double fac = 1 - z * z * z;
                lam *= rho > 0.75 ? 0.05 : fac > 1.0 / 3 ? fac : 1.0 / 3;
                if (lam < 1e-14) lam = 1e-14;
                nu = 2;
                small = f0 - f1 <= o->ftol * f0 && pred <= o->ftol * f0 ? small + 1 : 0;
                memcpy(p, t, np * sizeof(double));
                f0 = f1;
                accepted = 1;
                break;
            }
            lam *= nu, nu *= 2;
            if (lam > 1e12) break;
        }
        if (!accepted) { st = IODC_OK; break; } /* no downhill step left at machine precision */
        memcpy(m0, m1, n * sizeof(double));
        fill_jac(c, k, &w, p, vary, J); /* the accepted point is the one evaluated last */
    }
    {
        int nu_ = 0;
        double fd = 0;
        for (int i = 0; i < n; i++) {
            double r = (m0[i] - k->flux[i]) * k->sw[i];
            fd += r * r, nu_ += k->sw[i] > 0;
        }
        if (chi2) *chi2 = fd;
        if (err || cov) { /* like lmfit: covariance scaled by the reduced chi2 */
            double red = nu_ > nv ? fd / (nu_ - nv) : NAN;
            if (err) for (int j = 0; j < np; j++) err[j] = 0;
            if (cov) memset(cov, 0, sizeof(double) * np * np);
            for (int a = 0; a < nv; a++)
                for (int b = 0; b <= a; b++) A[a * nv + b] = H[a * nv + b];
            for (int a = 0; a < nv; a++) A[a * nv + a] *= 1 + 1e-14;
            if (cholesky(nv, A)) {
                if (err) for (int a = 0; a < nv; a++) err[idx[a]] = NAN;
            } else
                for (int a = 0; a < nv; a++) {
                    double e[IODC_MAXP] = {0};
                    e[a] = 1;
                    chol_solve(nv, A, e);
                    if (err) err[idx[a]] = sqrt(e[a] * red);
                    if (cov) for (int b = 0; b < nv; b++) cov[idx[a] * np + idx[b]] = e[b] * red;
                }
        }
    }
done:
    if (st >= IODC_NOCOVER) {
        if (chi2) *chi2 = NAN;
        if (err) for (int j = 0; j < np; j++) err[j] = NAN;
        for (int i = 0; i < n; i++) m0[i] = NAN;
    }
    if (model) memcpy(model, m0, n * sizeof(double));
    if (neval) *neval = ne;
    free(J);
    free(w.buf);
    return st;
}

#define ROW(a, s) ((a) ? (a) + (size_t)i * (s) : NULL)
int iodc_fit_many(const iodc_cfg *c, const iodc_chunk *k, int n, const iodc_opt *o, double *p, const unsigned char *vary,
                  const double *lo, const double *hi, const double *pm, const double *ps, double *err, double *cov,
                  double *chi2, int *neval, int *status, double *model, int stride, int nth) {
    int np = P_LSF + c->nlsf, bad = 0;
    (void)nth;
#pragma omp parallel for schedule(dynamic, 8) num_threads(nth > 0 ? nth : omp_get_max_threads()) reduction(+ : bad)
    for (int i = 0; i < n; i++) {
        int s = iodc_fit(c, k + i, o, p + (size_t)i * np, vary + (size_t)i * np, ROW(lo, np), ROW(hi, np), ROW(pm, np),
                         ROW(ps, np), ROW(err, np), ROW(cov, (size_t)np * np), ROW(chi2, 1), ROW(neval, 1), ROW(model, stride));
        if (status) status[i] = s;
        bad += s >= IODC_NOCOVER;
    }
    return bad;
}
int iodc_eval_many(const iodc_cfg *c, const iodc_chunk *k, int n, const double *p, double *model, double *jac, int stride,
                   int *status, int nth) {
    int np = P_LSF + c->nlsf, bad = 0;
    (void)nth;
#pragma omp parallel for schedule(dynamic, 8) num_threads(nth > 0 ? nth : omp_get_max_threads()) reduction(+ : bad)
    for (int i = 0; i < n; i++) {
        int s = iodc_eval(c, k + i, p + (size_t)i * np, model + (size_t)i * stride, ROW(jac, (size_t)stride * np));
        if (status) status[i] = s;
        bad += s != 0;
    }
    return bad;
}
