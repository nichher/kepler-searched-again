/* octnum.h - small numerical routines that reproduce what NASA's MATLAB code gets from Octave
 * (with this project's MATLAB stand-ins), for the C ports of NASA's gap filling.
 *
 * Arrays are column-major. "As Octave" notes name the Octave function or stand-in mirrored; the
 * same LAPACK/BLAS routines are called where Octave calls them, so results agree to rounding.
 * Functions returning int give 0 on success and -1 on bad input or allocation failure.
 */
#ifndef KR_OCTNUM_H
#define KR_OCTNUM_H

#ifdef __cplusplus
extern "C" {
#endif

/* statistics on a vector (MATLAB semantics: NaN for empty input or any NaN) */
double on_mean(const double *x, int n);
double on_std(const double *x, int n);                 /* normalised by n-1; 0 for n == 1 */
double on_var(const double *x, int n);
double on_median(const double *x, int n);
double on_mad1(const double *x, int n);                /* mad(x, 1): median(|x - median(x)|) */
double on_norm2(const double *x, int n);               /* Octave's scaled 2-norm accumulator */
double on_sumsq(const double *x, int n);

/* polyfit(x, y, order) with [p, S, mu] outputs, as Octave's polyfit.m (column-pivoted QR). */
typedef struct {
  int nx, nc;        /* points, coefficients (order + 1) */
  double *X;         /* nx*nc Vandermonde of the scaled x (S.X) */
  double *R;         /* nc*nc pivoted R (S.R) */
  int df;            /* S.df */
  double normr;      /* S.normr */
  double mu[2];      /* [mean(x), std(x)] */
} on_polyfit_s;
int  on_polyfit(const double *x, const double *y, int nx, int order, double *p, on_polyfit_s *S);
void on_polyfit_free(on_polyfit_s *S);
/* polyval(p, x, [], mu) (Horner) */
void on_polyval(const double *p, int nc, const double *x, int n, const double *mu, double *y);
/* polyconf(p, x, S, 'mu', mu, 'alpha', 0.05) as tests/octave/gate3b/shims/polyconf.m ('observation',
 * simopt off); delta may be NULL. Needs tinv(0.975, df): on_tinv975. */
int  on_polyconf(const double *p, const double *x, int n, const on_polyfit_s *S, double *y, double *delta);
double on_tinv975(int df);                             /* tinv(0.975, df) as Octave computes it */
/* exact 1-norm condition number of an upper-triangular matrix (condest estimates this) */
double on_cond1_upper(const double *R, int n);

/* interp1 */
void on_interp1_linear(const double *x, const double *y, int nx, const double *xi, int ni,
                       double extrap, double *yi);          /* extrap: value outside (NaN = NA) */
void on_interp1_nearest_extrap(const double *x, const double *y, int nx, const double *xi, int ni,
                               double *yi);
int  on_interp1_spline_extrap(const double *x, const double *y, int nx, const double *xi, int ni,
                              double *yi);                  /* not-a-knot, extrapolating */

/* sgolayfilt(x, p, n) as the Octave signal package (sgolay via pinv rows) */
int on_sgolayfilt(const double *x, int len, int p, int n, double *y);

/* xcorr(x, 'biased') lags 0..n-1 (what NASA keeps: r(length(x):end)), FFT-based as Octave signal */
int on_xcorr_biased_pos(const double *x, int n, double *r);

/* autoregressburg_modified(x, p): prediction errors E (p+1) and reflection coefficients k (p) */
int on_burg(const double *x, int n, int p, double *E, double *k);

/* A \ b for a small square system, with Octave's dispatch: Cholesky for a symmetric matrix with a
 * positive diagonal (falling back to LU), LU otherwise; an exactly singular LU falls back to the
 * minimum-norm least-squares solution as Octave does. b is overwritten with the solution. */
int on_solve_square(const double *A, int n, double *b);

#ifdef __cplusplus
}
#endif
#endif
