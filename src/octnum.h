/* octnum.h - numerical primitives that reproduce, bit for bit where possible, what GNU Octave 8.4
 * (with the statistics-1.6.3 and signal-1.4.5 packages loaded, as in our NASA TPS runs) computes
 * for the expressions used by NASA's gap-filling code.
 *
 * Why this matters: the C ports of fill_short_gaps & co. are validated by exact comparison with
 * NASA's m-files running under Octave. Tiny rounding differences can flip discrete decisions
 * (AIC model orders, outlier thresholds), so every primitive mirrors the operation order and the
 * BLAS / LAPACK / FFTW routine that Octave dispatches to for the same expression:
 *   - A' * y   -> ddot (one column) or dgemv('T');  A * x -> ddot (one row) or dgemv('N')
 *   - x' * x   -> dsyrk (same operand on both sides)
 *   - A \ b    -> MatrixType probe; dtrtrs (triangular), dpotrf/dpotrs (symmetric, positive
 *                 diagonal), dgetrf/dgetrs (full), dgelsd (singular LU); 1x1 -> scalar division
 *   - A / R    -> transposed solve, dtrtrs(.., 'T', ..) for triangular R
 *   - qr(X, 0) -> dgeqp3 (3 outputs) or dgeqrf, then dorgqr
 *   - fft / ifft -> FFTW r2c + conjugate fill, in-place c2c backward, FFTW_ESTIMATE
 * Link against the same libblas.so.3 / liblapack.so.3 / libfftw3.so.3 as Octave (in a mex file
 * this is automatic) and run single-threaded (OMP_NUM_THREADS=1) for reproducible BLAS results.
 *
 * Statistics follow the statistics package's "shadow9" functions, which replace Octave 8's own
 * median / mad / mean / var / std when the package is loaded:
 *   median(vector), n even : a + (b - a) / 2          (a, b the two middle values)
 *   mad(vector, 1)         : c = (a + b) / 2, then (v_k + v_k+1) / 2 of the sorted |x - c|
 *   var(vector)            : sumsq(x - sum(x)/n) / (n - 1); 0 for one finite value
 * All arrays are column-major and indices are 0-based unless stated otherwise. */
#ifndef OCTNUM_H
#define OCTNUM_H

#ifdef __cplusplus
extern "C" {
#endif

/* ---------------------------------------------------------------- statistics (vectors) */
double on_sum(const double *x, int n);                 /* sequential sum, as Octave's sum      */
double on_mean(const double *x, int n);                /* sum(x) / n; NaN for n == 0           */
double on_var(const double *x, int n);                 /* shadow9 var                          */
double on_std(const double *x, int n);                 /* sqrt(var)                            */
double on_median(const double *x, int n);              /* shadow9 median; NaN if empty or NaN  */
double on_mad1(const double *x, int n);                /* shadow9 mad(x, 1)                    */
double on_norm2(const double *x, int n);               /* norm(x), Octave's scaled accumulator */
double on_pow2(double x);                              /* scalar x^2 (Octave: std::pow(x, 2))  */
double on_select(double *x, int n, int k);            /* k-th smallest (0-based), in place, no NaN */
void   on_sort(double *x, int n);                      /* ascending, NaN last                  */
void   on_sort_descend(double *x, int n);              /* descending, NaN first                */

/* ---------------------------------------------------------------- dense linear algebra */
void on_mtv(const double *A, int m, int k, const double *y, double *out);  /* out = A' * y (k)  */
void on_mv(const double *A, int m, int k, const double *x, double *out);   /* out = A * x (m)   */
double on_dot_same(const double *x, int n);            /* x' * x with x the same variable (dsyrk) */
/* B (n x nrhs) <- A \ B with Octave's dispatch. Returns 0, or -1 on allocation / LAPACK error.
 * *singular (if non-NULL) is set when Octave would warn that the matrix is singular. */
int on_mldivide(const double *A, int n, double *B, int nrhs, int *singular);
/* E (m x n) = A (m x n) / R (n x n), Octave's mrdivide. */
int on_mrdivide(const double *A, int m, int n, const double *R, double *E);

typedef struct {
  int m, n;          /* X is m x n, m >= n */
  double *Q;         /* m x n (economy)     */
  double *R;         /* n x n upper         */
  int *perm;         /* 0-based column permutation, X(:, perm) = Q * R; NULL if unpivoted */
} on_qr_t;
int on_qr_econ(const double *X, int m, int n, int pivot, int want_q, on_qr_t *out);
void on_qr_free(on_qr_t *q);

/* ---------------------------------------------------------------- polynomials */
typedef struct {
  int nx, nc;        /* points, coefficients (order + 1)                         */
  int df;            /* max(0, nx - nc)                                          */
  double normr;      /* norm(yf - y)                                             */
  int use_mu;        /* centred and scaled (three-output polyfit)                */
  double mu[2];      /* [mean(x), std(x)]                                        */
  double *X;         /* vander(xs, nc), nx x nc                                  */
  double *R;         /* R of the pivoted economy QR, nc x nc                     */
} on_polyfit_s;
/* [p, S, mu] = polyfit(x, y, order) (use_mu = 1) or [p, S] = polyfit(x, y, order) (use_mu = 0).
 * p has order + 1 entries, highest power first. Returns 0 on success. */
int on_polyfit(const double *x, const double *y, int nx, int order, int use_mu, double *p,
               on_polyfit_s *S);
void on_polyfit_free(on_polyfit_s *S);
/* y = polyval(p, x) or, with mu, polyval(p, x, [], mu) */
void on_polyval(const double *p, int nc, const double *x, int n, const double *mu, double *y);
/* [y, delta] = polyconf(p, x, S, 'mu', mu, 'alpha', 0.05) as our MATLAB stand-in computes it
 * (prediction interval for a new observation). delta may be NULL. */
int on_polyconf(const double *p, const double *x, int n, const on_polyfit_s *S, double *y,
                double *delta);
double on_tinv975(int df);                             /* tinv(0.975, df), statistics-1.6.3   */

/* ---------------------------------------------------------------- interpolation */
/* interp1(x, y, xi, 'linear', extrap): out-of-range points get extrap (NAN for Octave's NA) */
void on_interp1_linear(const double *x, const double *y, int nx, const double *xi, int ni,
                       double extrap, double *yi);
/* interp1(x, y, xi, 'nearest', 'extrap') */
void on_interp1_nearest_extrap(const double *x, const double *y, int nx, const double *xi, int ni,
                               double *yi);
/* interp1(x, y, xi, 'spline') with our stand-in's extrapolation (spline.m, not-a-knot) */
int on_interp1_spline_extrap(const double *x, const double *y, int n, const double *xi, int ni,
                             double *yi);

/* ---------------------------------------------------------------- filters, correlation, AR */
int on_sgolayfilt(const double *x, int len, int p, int n, double *y);  /* sgolayfilt(x, p, n) */
/* r(1:n) of xcorr(x, 'biased') taken from lag 0: r(l) = autocorrelation at lag l */
int on_xcorr_biased_pos(const double *x, int n, double *r);
/* [a, E, k] = autoregressburg_modified(x, p): a has p + 1 entries, E p + 1, k p */
int on_burg(const double *x, int n, int p, double *a, double *E, double *k);
/* E only, bitwise equal to on_burg's E (speed) */
int on_burg_energy(const double *x, int n, int p, double *E);

#ifdef __cplusplus
}
#endif
#endif
