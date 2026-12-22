/* iodc: iodine-cell radial-velocity forward model and fitter (C11 + OpenMP).
 *
 * The physical model and its conventions follow pyodine (Heeren et al. 2023), MIT licence,
 * Copyright (c) 2021 Paul Heeren, Rene Tronsgaard-Rasmussen, Frank Grundahl. See NOTICE.
 */
#ifndef IODC_H
#define IODC_H

/* parameter layout of one chunk: 9 common parameters, then the LSF parameters */
enum { P_VEL, P_TEM, P_IOD, P_W0, P_W1, P_W2, P_C0, P_C1, P_C2, P_LSF };
#define IODC_MAXLSF 24
#define IODC_MAXP (P_LSF + IODC_MAXLSF)

/* LSF kinds */
enum {
    LSF_GAUSS = 0,      /* 1 param: FWHM in pixels, unit sum, not recentred                         */
    LSF_MULTIGAUSS = 1, /* ngauss Gaussians, amplitude[central]=1; clipped at 0, recentred, unit sum */
    LSF_TABLE = 2,      /* L = table[0] + sum_k p_k table[k]; tables given per chunk                 */
    LSF_HERMITE = 3     /* sigma, h3..; Gaussian x (1 + sum h_n He_n), recentred, unit sum           */
};

typedef struct {
    int osample;               /* fine samples per pixel (even)                            */
    int halfwidth;             /* LSF half width in pixels                                 */
    int lsf_kind, nlsf;        /* kind and number of LSF parameters                        */
    int ngauss, central;       /* LSF_MULTIGAUSS set-up                                    */
    double gpos[IODC_MAXLSF + 1], gsig[IODC_MAXLSF + 1];
    int compat;                /* 1: atlas window follows the parameters, as pyodine does  */
    int hold;                  /* 1: template constant beyond its ends; 0: extrapolate (pyodine) */
    double soft;               /* >0: clip negative LSF values smoothly, y -> (y+sqrt(y^2+soft^2))/2 */
    int natlas;
    const double *awave, *aflux;
} iodc_cfg;

typedef struct {
    int npix, pad;             /* pixels in the chunk and padding on either side           */
    double wlo, whi;           /* smooth mode: wavelengths the frozen atlas window must enclose (0,0: from the start) */
    int ntem;                  /* template samples; 0 = no template (hot star)             */
    const double *flux, *sw;   /* data and sqrt(weight), npix each                         */
    const double *twave, *tflux;
    const double *lsftab;      /* LSF_TABLE: (nlsf+1) x nk values, else NULL               */
} iodc_chunk;

typedef struct {
    int maxiter;
    double ftol, lam0;         /* relative chi2 tolerance; initial damping */
} iodc_opt;

/* status codes */
enum { IODC_OK = 0, IODC_MAXIT = 1, IODC_NOCOVER = 2, IODC_NAN = 3, IODC_SINGULAR = 4 };

int iodc_lsf(const iodc_cfg *c, const double *plsf, const double *tab, double *L, double *dL);
int iodc_eval(const iodc_cfg *c, const iodc_chunk *k, const double *p, double *model, double *jac);
int iodc_fit(const iodc_cfg *c, const iodc_chunk *k, const iodc_opt *o, double *p, const unsigned char *vary,
             const double *lo, const double *hi, const double *pmean, const double *pisig,
             double *err, double *cov, double *chi2, int *neval, double *model);
/* arrays are [nchunk][np] etc.; model is [nchunk][stride]; any output may be NULL; returns failures */
int iodc_fit_many(const iodc_cfg *c, const iodc_chunk *k, int n, const iodc_opt *o, double *p,
                  const unsigned char *vary, const double *lo, const double *hi, const double *pmean,
                  const double *pisig, double *err, double *cov, double *chi2, int *neval, int *status, double *model,
                  int stride, int nthreads);
int iodc_eval_many(const iodc_cfg *c, const iodc_chunk *k, int n, const double *p, double *model, double *jac,
                   int stride, int *status, int nthreads);
#endif
