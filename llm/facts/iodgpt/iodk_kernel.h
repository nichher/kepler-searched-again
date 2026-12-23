/* iodk_kernel.h: the ONE numerical kernel of the iodine fit, shared by the CPU build (C11) and the GPU build (CUDA C++).
 *
 * Everything that decides a velocity lives here: forward model, analytic Jacobian, bounded Levenberg-Marquardt step
 * control and the convergence test. The file is plain C that is also valid C++/CUDA: no heap, no variable-length
 * arrays, no compiler extensions; all scratch memory is one caller-supplied block per chunk.
 *
 * Reproducibility contract: only + - * / sqrt floor fma are used (exp is computed here, not by a maths library), every
 * sum has a fixed order (iodk_dot: 8 fixed lanes), and both builds are compiled with floating-point contraction OFF
 * (gcc -ffp-contract=off, nvcc -fmad=false). The CPU and GPU builds then execute the same IEEE-754 double operations
 * in the same order. `make check-sync` verifies it.
 *
 * Model (smooth mode of iodc.c; conventions after pyodine, MIT, see NOTICE):
 *   model(pix) = cont(pix) * sum_k L(k) * bin{ [id*(A(lam)-1)+1] * [td*(T(lam/D)-1)+1] }
 * A: iodine atlas, T: stellar template, both cubic splines whose coefficients the host prepares (iodk_host.h).
 */
#ifndef IODK_KERNEL_H
#define IODK_KERNEL_H
#include <math.h>
#include <string.h>

#ifdef __CUDACC__
#define IODK_FN __host__ __device__ static inline
#else
#define IODK_FN static inline
#endif

#define IODK_VERSION 1
#define IODK_CLIGHT 299792458.0
#define IODK_MAXLSF 24
#define IODK_MAXP (9 + IODK_MAXLSF)
enum { K_VEL, K_TEM, K_IOD, K_W0, K_W1, K_W2, K_C0, K_C1, K_C2, K_LSF };
enum { IODK_OK = 0, IODK_MAXIT = 1, IODK_NOCOVER = 2, IODK_NAN = 3, IODK_SINGULAR = 4 };
enum { IODK_LSF_GAUSS = 0, IODK_LSF_MULTIGAUSS = 1, IODK_LSF_FIXED = 2 };

typedef struct {
    int os, hw;                 /* fine samples per pixel (even), LSF half width in pixels */
    int npix, pad;              /* pixels per chunk, padding on either side (>= hw) */
    int lsf_kind, nlsf;         /* GAUSS: nlsf = 1 (FWHM in pixels); MULTIGAUSS: nlsf = ngauss - 1 free amplitudes; FIXED: nlsf = 0, table per chunk */
    int ngauss, central;
    double gpos[IODK_MAXLSF + 1], gsig[IODK_MAXLSF + 1];
    int maxiter;
    double ftol, lam0;
} iodk_cfg;

typedef struct {
    const double *flux, *sw;    /* [npix] data and sqrt(weight) */
    const double *ax, *ac;      /* atlas knots [an] and spline coefficients [4*(an-1)], divided by the window mean */
    int an;
    const double *tx, *tc;      /* template knots [tn], coefficients [4*(tn-1)], divided by the template mean */
    int tn;
    const double *ltab;         /* FIXED: LSF [nk], unit sum */
    const double *lo, *hi;      /* [np] bounds (+-inf where free) */
    const double *pm, *ps;      /* [np] prior mean and 1/sigma, or both NULL */
    const unsigned char *vary;  /* [np] */
} iodk_chunk;

/* sizes derived from the configuration */
IODK_FN int iodk_nk(const iodk_cfg *c) { return 2 * c->hw * c->os + 1; }
IODK_FN int iodk_nf(const iodk_cfg *c) { return (c->npix + 2 * c->pad - 1) * c->os + 1 + 2 * (c->os / 2); }
IODK_FN int iodk_np(const iodk_cfg *c) { return K_LSF + c->nlsf; }
/* doubles of scratch per chunk */
IODK_FN long iodk_ws_size(const iodk_cfg *c) {
    long nf = iodk_nf(c), nk = iodk_nk(c), n = c->npix, np = iodk_np(c), ng = c->ngauss > 0 ? c->ngauss : 1, nl = c->nlsf > 0 ? c->nlsf : 1;
    return 17 * nf + (3 + nl) * nk + 3 * ng * nk + 6 * nk + ng + 5 * n + np * n + 2 * np * np + 8 * np + 16;
}

typedef struct {
    double *x, *lam, *q, *I, *dI, *T, *dT, *S, *Sb, *FI, *FT, *Bq;   /* fine grid [nf]; Bq [6][nf] */
    double *L, *R, *Rd, *dL;                                         /* LSF [nk], reversed, one reversed derivative, dL [nlsf][nk] */
    double *mg0, *g0, *g1, *y0, *y1, *k0, *k1, *df, *amp, *xk;       /* multi-Gaussian scratch; xk: LSF abscissa in pixels */
    double *cont, *conv, *m0, *m1, *res, *J;                         /* [npix]; J [np][npix] */
    double *H, *A, *g, *d, *t, *sc, *fix, *e;                        /* normal equations */
    double D, dD;
    int nf, nk, mar, np;
} iodk_ws;

/* exp(-y) for y >= 0 from elementary operations only (so that every platform returns the same bits); 0 beyond y = 700 */
IODK_FN double iodk_expm(double y) {
    double z, n, r, q;
    if (!(y < 700)) return 0;
    z = -y;
    n = floor(z * 1.4426950408889634074 + 0.5);
    r = (z - n * 6.93147180369123816490e-01) - n * 1.90821492927058770002e-10;
    q = 1.0 / 6227020800.0;
    q = q * r + 1.0 / 479001600; q = q * r + 1.0 / 39916800; q = q * r + 1.0 / 3628800; q = q * r + 1.0 / 362880;
    q = q * r + 1.0 / 40320; q = q * r + 1.0 / 5040; q = q * r + 1.0 / 720; q = q * r + 1.0 / 120;
    q = q * r + 1.0 / 24; q = q * r + 1.0 / 6; q = q * r + 0.5; q = q * r + 1; q = q * r + 1;
    {   /* q * 2^n, exactly: n is in [-1010, 0], so 2^n is a normal number whose bit pattern is written directly */
        long long bits = ((long long)(int)n + 1023) << 52;
        double two_n;
        memcpy(&two_n, &bits, sizeof two_n);
        return q * two_n;
    }
}

/* dot product with a fixed summation order: 8 lanes, then the tail. The lane loop vectorises without -ffast-math. */
IODK_FN double iodk_dot(int n, const double *a, const double *b) {
    double s[8] = {0, 0, 0, 0, 0, 0, 0, 0}, r;
    int i = 0, l;
    for (; i + 8 <= n; i += 8)
        for (l = 0; l < 8; l++) s[l] = fma(a[i + l], b[i + l], s[l]);   /* fma: one correctly rounded operation on every platform */
    r = ((s[0] + s[1]) + (s[2] + s[3])) + ((s[4] + s[5]) + (s[6] + s[7]));
    for (; i < n; i++) r += a[i] * b[i];
    return r;
}

IODK_FN int iodk_bracket(int n, const double *x, double v) { /* last i with x[i] <= v, clamped to 0..n-2 */
    int lo = 0, hi = n - 1, mid;
    while (hi - lo > 1) {
        mid = (lo + hi) / 2;
        if (x[mid] <= v) lo = mid; else hi = mid;
    }
    return lo;
}

/* cubic spline (piecewise polynomials c[4][n-1]) at ascending points v; hold: constant beyond the ends */
IODK_FN void iodk_spline(int n, const double *x, const double *c, int m, const double *v, double *s, double *ds, int hold) {
    const double *c0 = c, *c1 = c + (n - 1), *c2 = c + 2 * (n - 1), *c3 = c + 3 * (n - 1);
    int i = iodk_bracket(n, x, v[0]), j;
    for (j = 0; j < m; j++) {
        double q = v[j], d;
        int in = 1;
        while (i < n - 2 && x[i + 1] <= v[j]) i++;
        if (hold) {
            if (q < x[0]) { q = x[0]; in = 0; }
            if (q > x[n - 1]) { q = x[n - 1]; in = 0; }
        }
        d = q - x[i];
        s[j] = c0[i] + d * (c1[i] + d * (c2[i] + d * c3[i]));
        ds[j] = in ? c1[i] + d * (2 * c2[i] + d * 3 * c3[i]) : 0;
    }
}

/* the scratch block is cut into the arrays; constant tables (pixel grid, Gaussians at zero offset) are filled */
IODK_FN void iodk_ws_init(const iodk_cfg *c, iodk_ws *w, double *b) {
    int nf = iodk_nf(c), nk = iodk_nk(c), n = c->npix, np = iodk_np(c), ng = c->ngauss > 0 ? c->ngauss : 1, nl = c->nlsf > 0 ? c->nlsf : 1;
    int half = (c->npix + 2 * c->pad) / 2, j, g;
    w->nf = nf; w->nk = nk; w->mar = c->os / 2; w->np = np;
    w->x = b; b += nf; w->lam = b; b += nf; w->q = b; b += nf; w->I = b; b += nf; w->dI = b; b += nf; w->T = b; b += nf;
    w->dT = b; b += nf; w->S = b; b += nf; w->Sb = b; b += nf; w->FI = b; b += nf; w->FT = b; b += nf; w->Bq = b; b += 6 * nf;
    w->L = b; b += nk; w->R = b; b += nk; w->Rd = b; b += nk; w->dL = b; b += nl * nk;
    w->mg0 = b; b += ng * nk; w->g0 = b; b += ng * nk; w->g1 = b; b += ng * nk;
    w->y0 = b; b += nk; w->y1 = b; b += nk; w->k0 = b; b += nk; w->k1 = b; b += nk; w->df = b; b += nk; w->amp = b; b += ng; w->xk = b; b += nk;
    w->cont = b; b += n; w->conv = b; b += n; w->m0 = b; b += n; w->m1 = b; b += n; w->res = b; b += n; w->J = b; b += np * n;
    w->H = b; b += np * np; w->A = b; b += np * np;
    w->g = b; b += np; w->d = b; b += np; w->t = b; b += np; w->sc = b; b += np; w->fix = b; b += np; w->e = b; b += np;
    for (j = 0; j < nf; j++) w->x[j] = (double)(j - w->mar) / c->os - half;
    for (j = 0; j < nk; j++) w->xk[j] = (double)(j - c->hw * c->os) / c->os;
    if (c->lsf_kind == IODK_LSF_MULTIGAUSS)
        for (g = 0; g < c->ngauss; g++)
            for (j = 0; j < nk; j++) {
                double u = ((double)(j - c->hw * c->os) / c->os - c->gpos[g]) * (1 / c->gsig[g]);
                w->mg0[g * nk + j] = iodk_expm(0.5 * u * u);
            }
}

/* multi-Gaussian LSF: amplitudes p (central one fixed at 1), negative values clipped, recentred on its centroid, unit sum.
 * deriv: also dL[nlsf][nk]. Returns non-zero if the LSF has no positive part. */
IODK_FN int iodk_lsf_mg(const iodk_cfg *c, iodk_ws *w, const double *p, int deriv) {
    int nk = w->nk, ng = c->ngauss, cen = c->central, g, j, q, pass;
    double off = 0, sy0 = 0, sy = 0;
    for (g = 0, q = 0; g < ng; g++) w->amp[g] = g == cen ? 1.0 : p[q++];
    for (pass = 0; pass < 2; pass++) {
        double *y = pass ? w->y1 : w->y0, *G = pass ? w->g1 : w->g0, *kk = pass ? w->k1 : w->k0, sxy = 0;
        for (j = 0; j < nk; j++) y[j] = 0;
        if (pass) for (j = 0; j < nk; j++) w->df[j] = 0;
        for (g = 0; g < ng; g++) {
            double *Gg = G + g * nk, a = w->amp[g], is = 1 / c->gsig[g], sh = off - c->gpos[g];
            if (!pass) {
                for (j = 0; j < nk; j++) { Gg[j] = w->mg0[g * nk + j]; y[j] += a * Gg[j]; }
            } else {
                for (j = 0; j < nk; j++) {
                    double xj = w->xk[j], u = (xj + sh) * is;
                    Gg[j] = iodk_expm(0.5 * u * u);
                    y[j] += a * Gg[j];
                    w->df[j] -= a * Gg[j] * (xj + sh) * is * is;
                }
            }
        }
        sy = 0;
        for (j = 0; j < nk; j++) {
            double xj = w->xk[j];
            kk[j] = y[j] > 0 ? 1.0 : 0.0;
            if (y[j] < 0) y[j] = 0;
            sxy += xj * y[j]; sy += y[j];
        }
        if (!pass) {
            if (!(sy > 0)) return -1;
            off = sxy / sy; sy0 = sy;
        }
    }
    if (!(sy > 0)) return -1;
    for (j = 0; j < nk; j++) w->L[j] = w->y1[j] / sy;
    if (!deriv) return 0;
    for (g = 0, q = 0; g < ng; g++) {
        const double *a = w->g0 + g * nk, *b = w->g1 + g * nk;
        double num = 0, den = 0, sd = 0, doff, *d = w->dL + q * nk;
        if (g == cen) continue;
        for (j = 0; j < nk; j++) {
            double xj = w->xk[j];
            num += w->k0[j] * xj * a[j]; den += w->k0[j] * a[j];
        }
        doff = (num - off * den) / sy0;
        for (j = 0; j < nk; j++) { d[j] = w->k1[j] * (b[j] + w->df[j] * doff); sd += d[j]; }
        for (j = 0; j < nk; j++) d[j] = (d[j] - w->L[j] * sd) / sy;
        q++;
    }
    return 0;
}

/* trapezoid over one pixel on the fine grid; margins of os/2 samples are left zero */
IODK_FN void iodk_pixbin(const iodk_ws *w, int os, const double *src, double *out) {
    int h = os / 2, nf = w->nf, j, i;
    double f = 1.0 / os;
    for (j = 0; j < nf; j++) out[j] = 0;
    for (j = h; j < nf - h; j++) {
        double s = 0.5 * (src[j - h] + src[j + h]);
        for (i = 1 - h; i < h; i++) s += src[j + i];
        out[j] = s * f;
    }
}

/* out[i] = sum_k src[base + i*os + k] * ker[k] */
IODK_FN void iodk_corr(const iodk_cfg *c, const iodk_ws *w, const double *src, const double *ker, double *out) {
    int base = w->mar + c->pad * c->os - c->hw * c->os, i;
    for (i = 0; i < c->npix; i++) out[i] = iodk_dot(w->nk, src + base + i * c->os, ker);
}

/* model of one chunk; keeps what the Jacobian needs in the scratch */
IODK_FN int iodk_model(const iodk_cfg *c, const iodk_chunk *k, iodk_ws *w, const double *p, double *model, int deriv) {
    int nf = w->nf, nk = w->nk, n = c->npix, j, i;
    double beta, D, id = p[K_IOD], td = p[K_TEM], x0 = -(double)(n / 2);
    if (p[K_W2] == 0) for (j = 0; j < nf; j++) w->lam[j] = p[K_W0] + p[K_W1] * w->x[j];
    else for (j = 0; j < nf; j++) w->lam[j] = p[K_W0] + w->x[j] * (p[K_W1] + w->x[j] * p[K_W2]);
    if (!(w->lam[0] < w->lam[1]) || !(w->lam[nf - 2] < w->lam[nf - 1])) return IODK_NAN;
    if (!(w->lam[0] >= k->ax[0]) || !(w->lam[nf - 1] <= k->ax[k->an - 1])) return IODK_NOCOVER;
    iodk_spline(k->an, k->ax, k->ac, nf, w->lam, w->I, w->dI, 0);
    beta = p[K_VEL] / IODK_CLIGHT;
    if (!(fabs(beta) < 0.5)) return IODK_NAN;
    D = w->D = sqrt((1 + beta) / (1 - beta));
    w->dD = D / ((1 - beta) * (1 + beta)) / IODK_CLIGHT;
    for (j = 0; j < nf; j++) w->q[j] = w->lam[j] / D;
    iodk_spline(k->tn, k->tx, k->tc, nf, w->q, w->T, w->dT, 1);
    if (c->lsf_kind == IODK_LSF_FIXED) for (j = 0; j < nk; j++) w->L[j] = k->ltab[j];
    else if (c->lsf_kind == IODK_LSF_GAUSS) {
        double fw = p[K_LSF], s = 0, sd = 0;
        if (!(fw > 0)) return IODK_NAN;
        for (j = 0; j < nk; j++) {
            double xj = w->xk[j];
            w->L[j] = iodk_expm(2.77258872223978123768 * xj * xj / (fw * fw));
            s += w->L[j];
        }
        for (j = 0; j < nk; j++) w->L[j] /= s;
        for (j = 0; j < nk; j++) {
            double xj = w->xk[j];
            w->dL[j] = w->L[j] * 2 * 2.77258872223978123768 * xj * xj / (fw * fw * fw);
            sd += w->dL[j];
        }
        for (j = 0; j < nk; j++) w->dL[j] -= w->L[j] * sd;
    } else if (iodk_lsf_mg(c, w, p + K_LSF, deriv)) return IODK_NAN;
    for (j = 0; j < nk; j++) w->R[j] = w->L[nk - 1 - j];
    for (j = 0; j < nf; j++) {
        w->FI[j] = id * (w->I[j] - 1) + 1;
        w->FT[j] = td * (w->T[j] - 1) + 1;
        w->S[j] = w->FI[j] * w->FT[j];
    }
    iodk_pixbin(w, c->os, w->S, w->Sb);
    iodk_corr(c, w, w->Sb, w->R, w->conv);
    for (i = 0; i < n; i++) {
        double xp = x0 + i;
        w->cont[i] = p[K_C0] + xp * (p[K_C1] + xp * p[K_C2]);
        model[i] = w->conv[i] * w->cont[i];
    }
    return IODK_OK;
}

/* derivatives at the point last given to iodk_model(deriv=1): J[np][npix], only for parameters that vary */
IODK_FN void iodk_jac(const iodk_cfg *c, const iodk_chunk *k, iodk_ws *w, const double *p) {
    int nf = w->nf, nk = w->nk, n = c->npix, g, i, j, q;
    double x0 = -(double)(n / 2), id = p[K_IOD], td = p[K_TEM], D = w->D, f = -td * w->dD / (D * D), h = td / D;
    double *S = w->S; /* the model spectrum on the fine grid is no longer needed (its binned copy Sb is) */
    for (g = 0; g < c->nlsf; g++) {
        const double *d = w->dL + g * nk;
        double *out = w->J + (K_LSF + g) * n;
        if (!k->vary[K_LSF + g]) continue;
        for (j = 0; j < nk; j++) w->Rd[j] = d[nk - 1 - j];
        iodk_corr(c, w, w->Sb, w->Rd, out);
        for (i = 0; i < n; i++) out[i] *= w->cont[i];
    }
    for (i = 0; i < n; i++) {
        double xp = x0 + i;
        w->J[K_C0 * n + i] = w->conv[i];
        w->J[K_C1 * n + i] = w->conv[i] * xp;
        w->J[K_C2 * n + i] = w->conv[i] * xp * xp;
    }
    for (q = K_VEL; q <= K_W2; q++) {
        double *B = w->Bq + q * nf, *out = w->J + q * n;
        if (!k->vary[q]) continue;
        if (q == K_VEL) for (j = 0; j < nf; j++) S[j] = f * w->FI[j] * w->dT[j] * w->lam[j];
        else if (q == K_TEM) for (j = 0; j < nf; j++) S[j] = w->FI[j] * (w->T[j] - 1);
        else if (q == K_IOD) for (j = 0; j < nf; j++) S[j] = w->FT[j] * (w->I[j] - 1);
        else if (q == K_W0) for (j = 0; j < nf; j++) S[j] = id * w->dI[j] * w->FT[j] + h * w->FI[j] * w->dT[j];
        else if (q == K_W1) for (j = 0; j < nf; j++) S[j] = w->x[j] * (id * w->dI[j] * w->FT[j] + h * w->FI[j] * w->dT[j]);
        else for (j = 0; j < nf; j++) S[j] = w->x[j] * w->x[j] * (id * w->dI[j] * w->FT[j] + h * w->FI[j] * w->dT[j]);
        iodk_pixbin(w, c->os, S, B);
        iodk_corr(c, w, B, w->R, out);
        for (i = 0; i < n; i++) out[i] *= w->cont[i];
    }
}

IODK_FN int iodk_chol(int n, double *A) { /* lower triangle, in place, row-major */
    int i, j, k;
    for (j = 0; j < n; j++) {
        double d = A[j * n + j];
        for (k = 0; k < j; k++) d -= A[j * n + k] * A[j * n + k];
        if (!(d > 0)) return -1;
        d = sqrt(d);
        A[j * n + j] = d;
        for (i = j + 1; i < n; i++) {
            double s = A[i * n + j];
            for (k = 0; k < j; k++) s -= A[i * n + k] * A[j * n + k];
            A[i * n + j] = s / d;
        }
    }
    return 0;
}
IODK_FN void iodk_chol_solve(int n, const double *A, double *b) {
    int i, k;
    for (i = 0; i < n; i++) {
        for (k = 0; k < i; k++) b[i] -= A[i * n + k] * b[k];
        b[i] /= A[i * n + i];
    }
    for (i = n - 1; i >= 0; i--) {
        for (k = i + 1; k < n; k++) b[i] -= A[k * n + i] * b[k];
        b[i] /= A[i * n + i];
    }
}

IODK_FN double iodk_cost(const iodk_cfg *c, const iodk_chunk *k, int np, const double *m, const double *p) {
    double s = 0;
    int i, j;
    for (i = 0; i < c->npix; i++) {
        double r = k->sw[i] > 0 ? (m[i] - k->flux[i]) * k->sw[i] : 0;   /* a masked pixel (weight 0) may hold NaN: it must not reach the sum */
        s += r * r;
    }
    if (k->ps)
        for (j = 0; j < np; j++) {
            double r = (p[j] - k->pm[j]) * k->ps[j];
            s += r * r;
        }
    return s;
}

IODK_FN int iodk_finite(double v) { return v - v == 0; }

/* Bounded Levenberg-Marquardt for one chunk. p [np] in/out; err [np], chi2, neval, model [npix] out (any may be NULL
 * except p); ws: iodk_ws_size(c) doubles. Returns the status. Same step control as iodc_fit (iodc.c). */
IODK_FN int iodk_fit(const iodk_cfg *c, const iodk_chunk *k, double *p, double *err, double *chi2, int *neval, double *model, double *wsbuf) {
    iodk_ws W, *w = &W;
    int np = iodk_np(c), n = c->npix, nv = 0, st = IODK_MAXIT, ne = 0, a, b, i, j, it, small = 0, bad, tries, pass;
    int idx[IODK_MAXP], act[IODK_MAXP], fr[IODK_MAXP];
    unsigned char atb[IODK_MAXP];
    double lam = c->lam0 > 0 ? c->lam0 : 1e-3, nu = 2, f0;
    double *H, *A, *g, *d, *t, *sc, *fix, *J;
    iodk_ws_init(c, w, wsbuf);
    H = w->H; A = w->A; g = w->g; d = w->d; t = w->t; sc = w->sc; fix = w->fix; J = w->J;
    for (j = 0; j < np; j++) {
        if (k->vary[j]) idx[nv++] = j;
        if (p[j] < k->lo[j]) p[j] = k->lo[j];
        if (p[j] > k->hi[j]) p[j] = k->hi[j];
        sc[j] = 0;
    }
    bad = iodk_model(c, k, w, p, w->m0, 1);
    ne++;
    f0 = bad ? 0 : iodk_cost(c, k, np, w->m0, p);
    if (bad || !iodk_finite(f0)) {
        st = bad ? bad : IODK_NAN;
        goto done;
    }
    iodk_jac(c, k, w, p);
    for (it = 0; it <= c->maxiter; it++) {
        int accepted = 0, evaluated = 0;
        for (i = 0; i < n; i++) w->res[i] = k->sw[i] > 0 ? (w->m0[i] - k->flux[i]) * k->sw[i] : 0;
        for (a = 0; a < nv; a++) {
            double *ja = J + idx[a] * n;
            for (i = 0; i < n; i++) ja[i] *= k->sw[i];
            g[a] = iodk_dot(n, ja, w->res);
            for (b = 0; b <= a; b++) H[a * nv + b] = iodk_dot(n, ja, J + idx[b] * n);
        }
        if (k->ps)
            for (a = 0; a < nv; a++) {
                double q = k->ps[idx[a]];
                H[a * nv + a] += q * q;
                g[a] += q * q * (p[idx[a]] - k->pm[idx[a]]);
            }
        for (a = 0; a < nv; a++)
            if (H[a * nv + a] > sc[a]) sc[a] = H[a * nv + a];
        if (small >= 2) { st = IODK_OK; break; }
        if (it == c->maxiter) break;
        for (tries = 0; tries < 40; tries++) {
            int na = 0, solved = 0, nanstep = 0;
            double f1 = 0;
            int f1ok = 0;
            /* parameters sitting on a bound with the gradient pointing outwards are held */
            for (a = 0; a < nv; a++) {
                j = idx[a];
                if (p[j] <= k->lo[j] && g[a] > 0) continue;
                if (p[j] >= k->hi[j] && g[a] < 0) continue;
                atb[na] = 0;
                act[na++] = a;
            }
            /* damped step; a parameter that would cross a bound is put on it and the others are solved again */
            for (pass = 0; pass < IODK_MAXP; pass++) {
                int nfr = 0, hit = 0;
                for (a = 0; a < na; a++) if (!atb[a]) fr[nfr++] = a;
                solved = 1;
                if (!nfr) break;
                for (a = 0; a < nfr; a++) {
                    int ra = act[fr[a]];
                    double rhs = -g[ra];
                    for (b = 0; b < na; b++) if (atb[b]) {
                        int rb = act[b];
                        rhs -= (ra > rb ? H[ra * nv + rb] : H[rb * nv + ra]) * fix[b];
                    }
                    t[a] = rhs;
                    for (b = 0; b <= a; b++) A[a * nfr + b] = H[ra * nv + act[fr[b]]];
                    A[a * nfr + a] += lam * sc[ra] + 1e-300;
                }
                if (iodk_chol(nfr, A)) { solved = 0; break; }
                iodk_chol_solve(nfr, A, t);
                for (a = 0; a < nfr; a++) {
                    j = idx[act[fr[a]]];
                    d[fr[a]] = t[a];
                    if (p[j] + t[a] < k->lo[j]) { atb[fr[a]] = 1; hit = 1; fix[fr[a]] = k->lo[j] - p[j]; }
                    if (p[j] + t[a] > k->hi[j]) { atb[fr[a]] = 1; hit = 1; fix[fr[a]] = k->hi[j] - p[j]; }
                }
                if (!hit) break;
            }
            for (a = 0; a < na; a++) if (atb[a]) d[a] = fix[a];
            if (!solved) {
                lam = lam > 1e-12 ? lam * 10 : 1e-12;
                if (lam > 1e12) break;
                continue;
            }
            for (j = 0; j < np; j++) t[j] = p[j];
            for (a = 0; a < na; a++) {
                double v;
                j = idx[act[a]];
                v = p[j] + d[a];
                if (!iodk_finite(v)) nanstep = 1;
                if (v < k->lo[j]) v = k->lo[j];
                if (v > k->hi[j]) v = k->hi[j];
                t[j] = v;
            }
            if (!nanstep && !iodk_model(c, k, w, t, w->m1, 1)) {
                f1 = iodk_cost(c, k, np, w->m1, t);
                f1ok = iodk_finite(f1);
            }
            ne++;
            evaluated += f1ok;
            if (f1ok && f1 <= f0) {
                double pred = 0, rho, z, fac;
                for (a = 0; a < na; a++) {
                    double da = t[idx[act[a]]] - p[idx[act[a]]], hh = 0;
                    for (b = 0; b < na; b++) {
                        int r = act[a] > act[b] ? act[a] : act[b], s = act[a] > act[b] ? act[b] : act[a];
                        hh += H[r * nv + s] * (t[idx[act[b]]] - p[idx[act[b]]]);
                    }
                    pred -= da * (2 * g[act[a]] + hh);
                }
                rho = pred > 0 ? (f0 - f1) / pred : 0.5;
                z = 2 * rho - 1;
                fac = 1 - z * z * z;
                lam *= rho > 0.75 ? 0.05 : fac > 1.0 / 3 ? fac : 1.0 / 3;
                if (lam < 1e-14) lam = 1e-14;
                nu = 2;
                small = (f0 - f1 <= c->ftol * f0 && pred <= c->ftol * f0) ? small + 1 : 0;
                for (j = 0; j < np; j++) p[j] = t[j];
                f0 = f1;
                accepted = 1;
                break;
            }
            lam *= nu; nu *= 2;
            if (lam > 1e12) break;
        }
        /* no downhill step left at machine precision: converged. No trial could even be evaluated: not converged. */
        if (!accepted) {
            st = evaluated ? IODK_OK : IODK_MAXIT;
            /* the scratch holds the last rejected trial: restore the accepted point for the outputs */
            break;
        }
        for (i = 0; i < n; i++) w->m0[i] = w->m1[i];
        iodk_jac(c, k, w, p); /* the accepted point is the one evaluated last */
    }
    { /* a direction the data do not constrain at all: scaled normal matrix not positive definite */
        for (a = 0; a < nv; a++) d[a] = H[a * nv + a] > 0 ? 1 / sqrt(H[a * nv + a]) : 0;
        for (a = 0; a < nv; a++)
            for (b = 0; b <= a; b++) A[a * nv + b] = H[a * nv + b] * d[a] * d[b];
        if (iodk_chol(nv, A)) st = IODK_SINGULAR;
    }
    {
        int nu_ = 0;
        double fd = 0, red;
        for (i = 0; i < n; i++) {
            double r = k->sw[i] > 0 ? (w->m0[i] - k->flux[i]) * k->sw[i] : 0;
            fd += r * r;
            nu_ += k->sw[i] > 0;
        }
        if (chi2) *chi2 = fd;
        if (err) { /* like lmfit: covariance scaled by the reduced chi2 */
            red = nu_ > nv ? fd / (nu_ - nv) : sqrt(-1.0);
            for (j = 0; j < np; j++) err[j] = 0;
            for (a = 0; a < nv; a++)
                for (b = 0; b <= a; b++) A[a * nv + b] = H[a * nv + b];
            for (a = 0; a < nv; a++) A[a * nv + a] *= 1 + 1e-14;
            if (iodk_chol(nv, A)) {
                for (a = 0; a < nv; a++) err[idx[a]] = sqrt(-1.0);
            } else
                for (a = 0; a < nv; a++) {
                    for (b = 0; b < nv; b++) w->e[b] = 0;
                    w->e[a] = 1;
                    iodk_chol_solve(nv, A, w->e);
                    err[idx[a]] = sqrt(w->e[a] * red);
                }
        }
    }
done:
    if (st == IODK_SINGULAR) {
        if (err) for (j = 0; j < np; j++) err[j] = sqrt(-1.0);
    } else if (st >= IODK_NOCOVER) {
        if (chi2) *chi2 = sqrt(-1.0);
        if (err) for (j = 0; j < np; j++) err[j] = sqrt(-1.0);
        for (i = 0; i < n; i++) w->m0[i] = sqrt(-1.0);
        for (j = 0; j < np; j++) p[j] = sqrt(-1.0);
    }
    if (model) for (i = 0; i < n; i++) model[i] = w->m0[i];
    if (neval) *neval = ne;
    return st;
}
#endif
