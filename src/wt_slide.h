/* wt_slide.h - C99 + OpenMP port of wotan 2.1.2 sliding time-window robust detrenders.
 *
 * Ported from wotan 2.1.2 (MIT License, Copyright (c) 2019 Michael Hippke):
 *   wotan/flatten.py, wotan/slider.py, wotan/location_estimates.py,
 *   wotan/gaps.py, wotan/constants.py.
 *
 * Supported methods (wotan integer codes):
 *   1  WT_METHOD_BIWEIGHT        Tukey's biweight (default cval = 5.0)
 *   2  WT_METHOD_ANDREWSINEWAVE  Andrews' sine wave (default cval = 1.339)
 *   3  WT_METHOD_WELSCH          Welsch (default cval = 2.11)
 *   5  WT_METHOD_MEDIAN          Sliding median
 *   6  WT_METHOD_MEAN            Sliding mean (prefix sums)
 *   9  WT_METHOD_HAMPELFILT      Hampel filter (default cval = 3.0)
 *   10 WT_METHOD_HUBER_PSI       One-step Huber psi M-estimator (default cval = 1.28)
 *
 * Mask semantics (matching wotan's running_segment):
 *   mask == NULL: all points are usable.
 *   mask[i] != 0: usable sample (included in window fits).
 *   mask[i] == 0: masked sample (excluded from window fits; trend is still evaluated at i).
 *   Note: Python wotan.flatten(..., mask=...) takes the boolean inverse (True = masked).
 *
 * Return codes:
 *   0               WT_OK          Success.
 *  -1               WT_ERR_ARG     Invalid argument (NULL pointer, n == 0, non-finite/non-positive
 *                                  window_length, non-finite edge_cutoff/break_tolerance/cval,
 *                                  or non-monotonic batch offsets).
 *  -2               WT_ERR_METHOD  Unsupported method code.
 *  -3               WT_ERR_MEM     Host memory allocation failure.
 *  -10              WT_ERR_CUDA    CUDA runtime or kernel error (used by wt_slide_cuda).
 */
#ifndef KR_WT_SLIDE_H
#define KR_WT_SLIDE_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

#define WT_OK          0
#define WT_ERR_ARG    -1
#define WT_ERR_METHOD -2
#define WT_ERR_MEM    -3
#define WT_ERR_CUDA  -10

#define WT_METHOD_BIWEIGHT        1
#define WT_METHOD_ANDREWSINEWAVE  2
#define WT_METHOD_WELSCH          3
#define WT_METHOD_MEDIAN          5
#define WT_METHOD_MEAN            6
#define WT_METHOD_HAMPELFILT      9
#define WT_METHOD_HUBER_PSI      10

#define WT_FTOL          1e-6  /* wotan.constants.FTOL */
#define WT_MAX_ITER      1000  /* IRLS iteration cap in location_iter_core */

/* Return wotan's default cval for a method code (0.0 for median/mean/unknown). */
double wt_default_cval(int method);

/* Return 1 if method is one of the supported codes above, 0 otherwise. */
int wt_method_valid(int method);

/* Validate common arguments and resolve effective break_tolerance and cval.
 * break_tolerance < 0 -> window_length / 2; break_tolerance == 0 -> INFINITY.
 * cval <= 0 -> wt_default_cval(method). */
int wt_resolve_params(double window_length, double edge_cutoff, double break_tolerance,
                      double cval, int method, double *bt_out, double *cval_out);

/* Preprocessed light curve: finite (time, flux) points, stably sorted by ascending time,
 * split into gap-separated segments. Exposed so wt_slide_cuda can share host bookkeeping. */
typedef struct {
  size_t n_in;          /* original input length */
  size_t n_valid;       /* number of finite (time, flux) points */
  size_t n_seg;         /* number of gap-separated segments */
  double *time;         /* [n_valid] sorted finite times */
  double *flux;         /* [n_valid] corresponding finite fluxes */
  unsigned char *mask;  /* [n_valid] 1 = usable, 0 = masked */
  size_t *orig_idx;     /* [n_valid] index in original input array */
  size_t *seg_off;      /* [n_seg + 1] segment boundaries in [0, n_valid] */
} wt_prepared;

int  wt_prepare(const double *time, const double *flux, const unsigned char *mask,
                size_t n, double break_tolerance, wt_prepared *out);
void wt_prepared_free(wt_prepared *p);

/* Compute the sliding time-window trend for a single light curve of length n.
 * Writes trend[0..n-1] in input order. Non-finite inputs and points with no usable window
 * samples (or outside edge_cutoff, or with trend == 0) receive NAN. */
int wt_flatten(const double *time, const double *flux, const unsigned char *mask, size_t n,
               double window_length, double edge_cutoff, double break_tolerance,
               double cval, int method, double *trend);

/* Compute trends for nstar concatenated light curves (star s occupies [offset[s], offset[s+1])).
 * offset has length nstar + 1 with offset[0] == 0 and offset[s] <= offset[s+1].
 * Parallelized over stars with OpenMP when compiled with -fopenmp. */
int wt_flatten_batch(const double *time, const double *flux, const unsigned char *mask,
                     size_t nstar, const size_t *offset,
                     double window_length, double edge_cutoff, double break_tolerance,
                     double cval, int method, double *trend);

#ifdef __cplusplus
}
#endif
#endif
