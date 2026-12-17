/* wt_slide_cuda.h - CUDA (FP64) port of wotan 2.1.2 sliding time-window robust detrenders.
 *
 * Ported from wotan 2.1.2 (MIT License, Copyright (c) 2019 Michael Hippke):
 *   wotan/flatten.py, wotan/slider.py, wotan/location_estimates.py,
 *   wotan/gaps.py, wotan/constants.py.
 *
 * Host code performs NaN removal, stable time sorting, gap splitting, and edge-cutoff
 * bookkeeping (reusing wt_prepare from wt_slide.h); the GPU kernel computes the per-point
 * window location estimate in FP64 with dynamically sized per-thread global scratch memory.
 *
 * Return codes: WT_OK (0), WT_ERR_ARG (-1), WT_ERR_METHOD (-2), WT_ERR_MEM (-3),
 * WT_ERR_CUDA (-10).
 */
#ifndef KR_WT_SLIDE_CUDA_H
#define KR_WT_SLIDE_CUDA_H

#include "wt_slide.h"

#ifdef __cplusplus
extern "C" {
#endif

/* CUDA version of wt_flatten_batch for nstar concatenated light curves (FP64).
 * Same arguments, mask semantics, and error codes as wt_flatten_batch in wt_slide.h,
 * plus WT_ERR_CUDA (-10) on any CUDA runtime or kernel error. */
int wt_flatten_batch_cuda(const double *time, const double *flux, const unsigned char *mask,
                          size_t nstar, const size_t *offset,
                          double window_length, double edge_cutoff, double break_tolerance,
                          double cval, int method, double *trend);

#ifdef __cplusplus
}
#endif
#endif
