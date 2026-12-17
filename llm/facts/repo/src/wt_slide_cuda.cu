/* wt_slide_cuda.cu - CUDA (FP64) port of wotan 2.1.2 sliding time-window robust detrenders.
 *
 * Ported from wotan 2.1.2 (MIT License, Copyright (c) 2019 Michael Hippke):
 *   wotan/flatten.py, wotan/slider.py, wotan/location_estimates.py,
 *   wotan/gaps.py, wotan/constants.py.
 */
#include "wt_slide_cuda.h"

#include <cuda_runtime.h>
#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#define WT_CUDA_PI 3.141592653589793238462643383279502884

/* ---------- Device helpers ---------- */

__device__ static size_t d_lower_bound(const double *arr, size_t lo, size_t hi, double val) {
  while (lo < hi) {
    size_t mid = lo + ((hi - lo) >> 1);
    if (arr[mid] < val) lo = mid + 1;
    else hi = mid;
  }
  return lo;
}

/* Iterative 3-way quickselect with median-of-three pivot.
 * Places the k-th smallest element at a[k], with all a[0..k-1] <= a[k] and a[k+1..n-1] >= a[k].
 * O(n) average and O(n) on constant or sorted inputs; zero recursion. */
__device__ static double d_quickselect(double *a, size_t n, size_t k, size_t *lt_out) {
  size_t lo = 0;
  size_t hi = n - 1;
  while (lo < hi) {
    size_t mid = lo + ((hi - lo) >> 1);
    double x = a[lo], y = a[mid], z = a[hi];
    double pivot;
    if ((x <= y && y <= z) || (z <= y && y <= x)) pivot = y;
    else if ((y <= x && x <= z) || (z <= x && x <= y)) pivot = x;
    else pivot = z;

    /* 3-way partition: a[lo..lt-1] < pivot, a[lt..gt] == pivot, a[gt+1..hi] > pivot */
    size_t lt = lo;
    size_t i = lo;
    size_t gt = hi;
    while (i <= gt) {
      double v = a[i];
      if (v < pivot) {
        a[i] = a[lt];
        a[lt] = v;
        lt++;
        i++;
      } else if (v > pivot) {
        a[i] = a[gt];
        a[gt] = v;
        if (gt == 0) break;
        gt--;
      } else {
        i++;
      }
    }
    if (k < lt) {
      hi = lt - 1;
    } else if (k > gt) {
      lo = gt + 1;
    } else {
      *lt_out = lt;
      return a[k];
    }
  }
  *lt_out = lo;
  return a[k];
}

__device__ static double d_median_inplace(double *a, size_t n) {
  size_t k = n / 2;
  size_t lt = 0;
  double hi_mid = d_quickselect(a, n, k, &lt);
  if (n & 1u) return hi_mid;
  /* For even n, the (k-1)-th smallest is max(a[0..k-1]); if k > lt, a[k-1] == hi_mid. */
  if (k > lt) return hi_mid;
  double lo_mid = a[0];
  for (size_t i = 1; i < k; i++) {
    if (a[i] > lo_mid) lo_mid = a[i];
  }
  return 0.5 * (lo_mid + hi_mid);
}

__device__ static double d_irls_step(const double *data, size_t n, double center,
                                     double cmad, int method) {
  double sum_dw = 0.0;
  double sum_w = 0.0;
  if (method == WT_METHOD_BIWEIGHT) {
    for (size_t j = 0; j < n; j++) {
      double distance = data[j] - center;
      double dmad = distance * cmad;
      if (fabs(dmad) >= 1.0) continue;
      double t = 1.0 - dmad * dmad;
      double weight = t * t;
      sum_dw += distance * weight;
      sum_w += weight;
    }
  } else if (method == WT_METHOD_ANDREWSINEWAVE) {
    for (size_t j = 0; j < n; j++) {
      double distance = data[j] - center;
      double dmad = distance * cmad;
      if (dmad == 0.0) dmad = 1e-10;
      if (fabs(dmad) >= WT_CUDA_PI) continue;
      double weight = sin(dmad) / dmad;
      sum_dw += distance * weight;
      sum_w += weight;
    }
  } else { /* WT_METHOD_WELSCH */
    for (size_t j = 0; j < n; j++) {
      double distance = data[j] - center;
      double dmad = distance * cmad;
      if (fabs(dmad) >= 1.0) continue;
      double weight = exp(-0.5 * dmad * dmad);
      sum_dw += distance * weight;
      sum_w += weight;
    }
  }
  return center + sum_dw / sum_w;
}

__device__ static double d_location_iter_core(const double *data, size_t n, double med,
                                              double mad, double cval, int method) {
  double center = med;
  if (mad == 0.0) return center;

  double cmad = 1.0 / (cval * mad);
  double tol = WT_FTOL * mad;
  int n_iter = 0;

  while (n_iter < WT_MAX_ITER) {
    double c1 = d_irls_step(data, n, center, cmad, method);
    n_iter++;
    if (fabs(c1 - center) <= tol || n_iter >= WT_MAX_ITER) return c1;

    double c2 = d_irls_step(data, n, c1, cmad, method);
    n_iter++;
    if (fabs(c2 - c1) <= tol) return c2;

    double step1 = c1 - center;
    double step2 = c2 - c1;
    center = c2;
    if (method == WT_METHOD_BIWEIGHT && step1 != 0.0) {
      double rate = step2 / step1;
      if (rate > 0.0 && rate < 0.9) {
        center = c2 + step2 * rate / (1.0 - rate);
      }
    }
  }
  return center;
}

/* ---------- Kernel ---------- */

__global__ static void wt_slide_kernel(
    const double *__restrict__ time,
    const double *__restrict__ flux,
    const unsigned char *__restrict__ mask,
    const size_t *__restrict__ seg_start,
    const size_t *__restrict__ seg_end,
    const size_t *__restrict__ eval_idx,
    const size_t *__restrict__ eval_seg,
    size_t n_eval,
    double half_window,
    double cval,
    int method,
    double *__restrict__ scratch,
    size_t max_win,
    double *__restrict__ out) {
  size_t tid = (size_t)blockIdx.x * (size_t)blockDim.x + (size_t)threadIdx.x;
  size_t stride = (size_t)gridDim.x * (size_t)blockDim.x;

  double *buf = (scratch && max_win > 0) ? (scratch + tid * (2 * max_win)) : NULL;
  double *dev = buf ? (buf + max_win) : NULL;

  for (size_t e = tid; e < n_eval; e += stride) {
    size_t idx = eval_idx[e];
    size_t seg = eval_seg[e];
    size_t s0 = seg_start[seg];
    size_t s1 = seg_end[seg];
    double ti = time[idx];

    size_t lo = d_lower_bound(time, s0, s1, ti - half_window);
    size_t hi = d_lower_bound(time, s0, s1, ti + half_window);

    if (method == WT_METHOD_MEAN) {
      double ref = flux[s0];
      double sum = 0.0;
      size_t cnt = 0;
      for (size_t j = lo; j < hi; j++) {
        if (mask[j]) {
          sum += flux[j] - ref;
          cnt++;
        }
      }
      double res = (cnt > 0) ? (ref + sum / (double)cnt) : (double)NAN;
      out[e] = (res == 0.0) ? (double)NAN : res;
      continue;
    }

    size_t nw = 0;
    for (size_t j = lo; j < hi; j++) {
      if (mask[j]) buf[nw++] = flux[j];
    }
    if (nw == 0) {
      out[e] = (double)NAN;
      continue;
    }

    double med = d_median_inplace(buf, nw);
    double res;
    if (method == WT_METHOD_MEDIAN) {
      res = med;
    } else {
      for (size_t j = 0; j < nw; j++) dev[j] = fabs(buf[j] - med);
      double mad = d_median_inplace(dev, nw);
      if (method == WT_METHOD_HAMPELFILT) {
        double thresh = cval * mad;
        double sum = 0.0;
        for (size_t j = 0; j < nw; j++) {
          sum += (fabs(buf[j] - med) >= thresh) ? med : buf[j];
        }
        res = sum / (double)nw;
      } else if (method == WT_METHOD_HUBER_PSI) {
        if (mad == 0.0) {
          res = med;
        } else {
          double inv_mad = 1.0 / mad;
          double a = 0.0;
          size_t b = 0;
          for (size_t j = 0; j < nw; j++) {
            double y = (buf[j] - med) * inv_mad;
            if (fabs(y) <= cval) b++;
            if (y > cval) y = cval;
            else if (y < -cval) y = -cval;
            a += y;
          }
          res = (b == 0) ? med : (med + mad * a / (double)b);
        }
      } else {
        res = (mad == 0.0) ? med : d_location_iter_core(buf, nw, med, mad, cval, method);
      }
    }
    out[e] = (res == 0.0) ? (double)NAN : res;
  }
}

/* ---------- Host driver ---------- */

#define CUDA_CHECK(call) do { \
  if ((call) != cudaSuccess) { rc = WT_ERR_CUDA; goto cleanup; } \
} while (0)

extern "C" int wt_flatten_batch_cuda(
    const double *time, const double *flux, const unsigned char *mask,
    size_t nstar, const size_t *offset,
    double window_length, double edge_cutoff, double break_tolerance,
    double cval, int method, double *trend) {
  if (!time || !flux || !trend || !offset || nstar == 0) return WT_ERR_ARG;
  if (offset[0] != 0) return WT_ERR_ARG;
  for (size_t s = 0; s < nstar; s++) {
    if (offset[s + 1] < offset[s]) return WT_ERR_ARG;
  }

  double bt = 0.0, eff_cval = 0.0;
  int rc = wt_resolve_params(window_length, edge_cutoff, break_tolerance, cval, method,
                             &bt, &eff_cval);
  if (rc != WT_OK) return rc;

  /* Initialize all trend outputs to NAN. */
  size_t total_in = offset[nstar];
  for (size_t i = 0; i < total_in; i++) trend[i] = (double)NAN;

  /* Host-side preprocessing per star (reusing wt_prepare). */
  wt_prepared *preps = (wt_prepared *)calloc(nstar, sizeof(wt_prepared));
  double *h_time = NULL, *h_flux = NULL, *h_out = NULL;
  unsigned char *h_mask = NULL;
  size_t *h_seg_start = NULL, *h_seg_end = NULL;
  size_t *h_eval_idx = NULL, *h_eval_seg = NULL, *h_eval_out_pos = NULL;

  double *d_time = NULL, *d_flux = NULL, *d_out = NULL, *d_scratch = NULL;
  unsigned char *d_mask = NULL;
  size_t *d_seg_start = NULL, *d_seg_end = NULL, *d_eval_idx = NULL, *d_eval_seg = NULL;

  if (!preps) return WT_ERR_MEM;

  size_t total_valid = 0;
  size_t total_segs = 0;
  for (size_t s = 0; s < nstar; s++) {
    size_t a = offset[s], b = offset[s + 1];
    if (b == a) continue;
    rc = wt_prepare(time + a, flux + a, mask ? (mask + a) : NULL, b - a, bt, &preps[s]);
    if (rc != WT_OK) goto cleanup;
    total_valid += preps[s].n_valid;
    total_segs += preps[s].n_seg;
  }

  if (total_valid == 0 || total_segs == 0) {
    rc = WT_OK;
    goto cleanup;
  }

  h_time = (double *)malloc(total_valid * sizeof(double));
  h_flux = (double *)malloc(total_valid * sizeof(double));
  h_mask = (unsigned char *)malloc(total_valid * sizeof(unsigned char));
  h_seg_start = (size_t *)malloc(total_segs * sizeof(size_t));
  h_seg_end = (size_t *)malloc(total_segs * sizeof(size_t));
  h_eval_idx = (size_t *)malloc(total_valid * sizeof(size_t));
  h_eval_seg = (size_t *)malloc(total_valid * sizeof(size_t));
  h_eval_out_pos = (size_t *)malloc(total_valid * sizeof(size_t));
  if (!h_time || !h_flux || !h_mask || !h_seg_start || !h_seg_end ||
      !h_eval_idx || !h_eval_seg || !h_eval_out_pos) {
    rc = WT_ERR_MEM;
    goto cleanup;
  }

  { /* scope for the variables below, see the note before cleanup: */
  double half_win = window_length * 0.5;
  double ec = (edge_cutoff > half_win) ? half_win : edge_cutoff;

  size_t v_cur = 0;
  size_t seg_cur = 0;
  size_t n_eval = 0;
  size_t max_win = 1;

  for (size_t s = 0; s < nstar; s++) {
    wt_prepared *p = &preps[s];
    if (p->n_valid == 0) continue;
    size_t star_base = offset[s];

    memcpy(h_time + v_cur, p->time, p->n_valid * sizeof(double));
    memcpy(h_flux + v_cur, p->flux, p->n_valid * sizeof(double));
    memcpy(h_mask + v_cur, p->mask, p->n_valid * sizeof(unsigned char));

    for (size_t g = 0; g < p->n_seg; g++) {
      size_t g0 = p->seg_off[g];
      size_t g1 = p->seg_off[g + 1];
      size_t glen = g1 - g0;
      size_t abs0 = v_cur + g0;
      size_t abs1 = v_cur + g1;
      h_seg_start[seg_cur] = abs0;
      h_seg_end[seg_cur] = abs1;

      const double *st = p->time + g0;
      double low_t = st[0] + ec;
      double hi_t = st[glen - 1] - ec;
      if (low_t <= hi_t) {
        /* Linear sweep to find exact max window size for scratch allocation. */
        size_t lo = 0, hi = 0;
        for (size_t i = 0; i < glen; i++) {
          double t_lo = st[i] - half_win;
          double t_hi = st[i] + half_win;
          while (lo < glen && st[lo] < t_lo) lo++;
          while (hi < glen && st[hi] < t_hi) hi++;
          if (st[i] >= low_t && st[i] <= hi_t) {
            size_t w = hi - lo;
            if (w > max_win) max_win = w;
            h_eval_idx[n_eval] = abs0 + i;
            h_eval_seg[n_eval] = seg_cur;
            h_eval_out_pos[n_eval] = star_base + p->orig_idx[g0 + i];
            n_eval++;
          }
        }
      }
      seg_cur++;
    }
    v_cur += p->n_valid;
  }

  if (n_eval == 0) {
    rc = WT_OK;
    goto cleanup;
  }

  h_out = (double *)malloc(n_eval * sizeof(double));
  if (!h_out) {
    rc = WT_ERR_MEM;
    goto cleanup;
  }

  /* Allocate device input/output buffers. */
  CUDA_CHECK(cudaMalloc((void **)&d_time, total_valid * sizeof(double)));
  CUDA_CHECK(cudaMalloc((void **)&d_flux, total_valid * sizeof(double)));
  CUDA_CHECK(cudaMalloc((void **)&d_mask, total_valid * sizeof(unsigned char)));
  CUDA_CHECK(cudaMalloc((void **)&d_seg_start, total_segs * sizeof(size_t)));
  CUDA_CHECK(cudaMalloc((void **)&d_seg_end, total_segs * sizeof(size_t)));
  CUDA_CHECK(cudaMalloc((void **)&d_eval_idx, n_eval * sizeof(size_t)));
  CUDA_CHECK(cudaMalloc((void **)&d_eval_seg, n_eval * sizeof(size_t)));
  CUDA_CHECK(cudaMalloc((void **)&d_out, n_eval * sizeof(double)));

  CUDA_CHECK(cudaMemcpy(d_time, h_time, total_valid * sizeof(double), cudaMemcpyHostToDevice));
  CUDA_CHECK(cudaMemcpy(d_flux, h_flux, total_valid * sizeof(double), cudaMemcpyHostToDevice));
  CUDA_CHECK(cudaMemcpy(d_mask, h_mask, total_valid * sizeof(unsigned char), cudaMemcpyHostToDevice));
  CUDA_CHECK(cudaMemcpy(d_seg_start, h_seg_start, total_segs * sizeof(size_t), cudaMemcpyHostToDevice));
  CUDA_CHECK(cudaMemcpy(d_seg_end, h_seg_end, total_segs * sizeof(size_t), cudaMemcpyHostToDevice));
  CUDA_CHECK(cudaMemcpy(d_eval_idx, h_eval_idx, n_eval * sizeof(size_t), cudaMemcpyHostToDevice));
  CUDA_CHECK(cudaMemcpy(d_eval_seg, h_eval_seg, n_eval * sizeof(size_t), cudaMemcpyHostToDevice));

  /* Launch geometry and dynamically sized per-thread scratch buffer. */
  const unsigned int block_size = 128;
  size_t n_workers = n_eval;
  if (method != WT_METHOD_MEAN) {
    size_t free_mem = 0, total_mem = 0;
    CUDA_CHECK(cudaMemGetInfo(&free_mem, &total_mem));
    size_t bytes_per_thread = 2 * max_win * sizeof(double);
    /* Use up to half of free VRAM (capped at 512 MiB) so large batches never OOM. */
    size_t budget = free_mem / 2;
    size_t cap = (size_t)512 * 1024 * 1024;
    if (budget > cap) budget = cap;
    size_t max_workers = budget / bytes_per_thread;
    if (max_workers == 0) {
      /* Try at least 1 thread if the window is very large but fits in free memory. */
      if (bytes_per_thread <= free_mem) max_workers = 1;
      else { rc = WT_ERR_CUDA; goto cleanup; }
    }
    if (n_workers > max_workers) n_workers = max_workers;
  }

  size_t grid_sz = (n_workers + block_size - 1) / block_size;
  if (method != WT_METHOD_MEAN) {
    /* Ensure scratch covers every launched thread (grid_sz * block_size). */
    size_t launched = grid_sz * (size_t)block_size;
    size_t free_mem = 0, total_mem = 0;
    CUDA_CHECK(cudaMemGetInfo(&free_mem, &total_mem));
    while (grid_sz > 1 && launched * 2 * max_win * sizeof(double) > free_mem / 2) {
      grid_sz--;
      launched = grid_sz * (size_t)block_size;
    }
    unsigned int launch_block = (launched * 2 * max_win * sizeof(double) <= free_mem)
                                    ? block_size
                                    : (unsigned int)(free_mem / (2 * max_win * sizeof(double)));
    if (launch_block == 0) { rc = WT_ERR_CUDA; goto cleanup; }
    size_t scratch_elems = grid_sz * (size_t)launch_block * 2 * max_win;
    CUDA_CHECK(cudaMalloc((void **)&d_scratch, scratch_elems * sizeof(double)));
    wt_slide_kernel<<<(unsigned int)grid_sz, launch_block>>>(
        d_time, d_flux, d_mask, d_seg_start, d_seg_end,
        d_eval_idx, d_eval_seg, n_eval, half_win, eff_cval, method,
        d_scratch, max_win, d_out);
  } else {
    wt_slide_kernel<<<(unsigned int)grid_sz, block_size>>>(
        d_time, d_flux, d_mask, d_seg_start, d_seg_end,
        d_eval_idx, d_eval_seg, n_eval, half_win, eff_cval, method,
        NULL, 0, d_out);
  }

  CUDA_CHECK(cudaGetLastError());
  CUDA_CHECK(cudaDeviceSynchronize());
  CUDA_CHECK(cudaMemcpy(h_out, d_out, n_eval * sizeof(double), cudaMemcpyDeviceToHost));

  for (size_t e = 0; e < n_eval; e++) {
    trend[h_eval_out_pos[e]] = h_out[e];
  }
  rc = WT_OK;

  } /* end of the block opened above: keeps goto cleanup from jumping over initialisations (C++ rule) */
cleanup:
  if (d_scratch) cudaFree(d_scratch);
  if (d_out) cudaFree(d_out);
  if (d_eval_seg) cudaFree(d_eval_seg);
  if (d_eval_idx) cudaFree(d_eval_idx);
  if (d_seg_end) cudaFree(d_seg_end);
  if (d_seg_start) cudaFree(d_seg_start);
  if (d_mask) cudaFree(d_mask);
  if (d_flux) cudaFree(d_flux);
  if (d_time) cudaFree(d_time);

  free(h_out);
  free(h_eval_out_pos);
  free(h_eval_seg);
  free(h_eval_idx);
  free(h_seg_end);
  free(h_seg_start);
  free(h_mask);
  free(h_flux);
  free(h_time);
  if (preps) {
    for (size_t s = 0; s < nstar; s++) wt_prepared_free(&preps[s]);
    free(preps);
  }
  return rc;
}
