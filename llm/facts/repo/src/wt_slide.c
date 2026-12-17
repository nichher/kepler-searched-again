/* wt_slide.c - C99 + OpenMP port of wotan 2.1.2 sliding time-window robust detrenders.
 *
 * Ported from wotan 2.1.2 (MIT License, Copyright (c) 2019 Michael Hippke):
 *   wotan/flatten.py, wotan/slider.py, wotan/location_estimates.py,
 *   wotan/gaps.py, wotan/constants.py.
 */
#include "wt_slide.h"

#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#ifdef _OPENMP
#include <omp.h>
#endif

#define WT_PI 3.141592653589793238462643383279502884

/* ---------- Parameter helpers ---------- */

int wt_method_valid(int method) {
  switch (method) {
    case WT_METHOD_BIWEIGHT:
    case WT_METHOD_ANDREWSINEWAVE:
    case WT_METHOD_WELSCH:
    case WT_METHOD_MEDIAN:
    case WT_METHOD_MEAN:
    case WT_METHOD_HAMPELFILT:
    case WT_METHOD_HUBER_PSI:
      return 1;
    default:
      return 0;
  }
}

double wt_default_cval(int method) {
  switch (method) {
    case WT_METHOD_BIWEIGHT:       return 5.0;
    case WT_METHOD_ANDREWSINEWAVE: return 1.339;
    case WT_METHOD_WELSCH:         return 2.11;
    case WT_METHOD_HAMPELFILT:     return 3.0;
    case WT_METHOD_HUBER_PSI:      return 1.28;
    default:                       return 0.0;
  }
}

int wt_resolve_params(double window_length, double edge_cutoff, double break_tolerance,
                      double cval, int method, double *bt_out, double *cval_out) {
  if (!wt_method_valid(method)) return WT_ERR_METHOD;
  if (!isfinite(window_length) || window_length <= 0.0) return WT_ERR_ARG;
  if (!isfinite(edge_cutoff)) return WT_ERR_ARG;
  if (isnan(break_tolerance)) return WT_ERR_ARG;
  if (isnan(cval) || isinf(cval)) return WT_ERR_ARG;

  if (break_tolerance < 0.0) {
    *bt_out = window_length * 0.5;
  } else if (break_tolerance == 0.0) {
    *bt_out = (double)INFINITY;
  } else {
    *bt_out = break_tolerance;
  }

  *cval_out = (cval <= 0.0) ? wt_default_cval(method) : cval;
  return WT_OK;
}

/* ---------- Stable merge sort (indices by key) ---------- */

static void merge_sort_idx(const double *key, size_t *idx, size_t *tmp, size_t n) {
  for (size_t width = 1; width < n; width <<= 1) {
    for (size_t i = 0; i < n; i += 2 * width) {
      size_t mid = i + width;
      if (mid > n) mid = n;
      size_t end = i + 2 * width;
      if (end > n) end = n;
      size_t a = i, b = mid, k = i;
      while (a < mid && b < end) {
        if (key[idx[a]] <= key[idx[b]]) {
          tmp[k++] = idx[a++];
        } else {
          tmp[k++] = idx[b++];
        }
      }
      while (a < mid) tmp[k++] = idx[a++];
      while (b < end) tmp[k++] = idx[b++];
    }
    memcpy(idx, tmp, n * sizeof(size_t));
  }
}

/* Iterative heapsort for sorting initial window buffers in-place (O(w log w) worst case). */
static void heapsort_double(double *a, size_t n) {
  if (n < 2) return;
  for (size_t start = n / 2; start > 0; ) {
    start--;
    size_t root = start;
    double val = a[root];
    for (;;) {
      size_t child = 2 * root + 1;
      if (child >= n) break;
      if (child + 1 < n && a[child] < a[child + 1]) child++;
      if (val >= a[child]) break;
      a[root] = a[child];
      root = child;
    }
    a[root] = val;
  }
  for (size_t end = n - 1; end > 0; end--) {
    double val = a[end];
    a[end] = a[0];
    size_t root = 0;
    for (;;) {
      size_t child = 2 * root + 1;
      if (child >= end) break;
      if (child + 1 < end && a[child] < a[child + 1]) child++;
      if (val >= a[child]) break;
      a[root] = a[child];
      root = child;
    }
    a[root] = val;
  }
}

/* ---------- Preprocessing: NaN removal, stable sort, gap splitting ---------- */

void wt_prepared_free(wt_prepared *p) {
  if (!p) return;
  free(p->time);
  free(p->flux);
  free(p->mask);
  free(p->orig_idx);
  free(p->seg_off);
  memset(p, 0, sizeof(*p));
}

int wt_prepare(const double *time, const double *flux, const unsigned char *mask,
               size_t n, double break_tolerance, wt_prepared *out) {
  memset(out, 0, sizeof(*out));
  out->n_in = n;

  size_t n_valid = 0;
  for (size_t i = 0; i < n; i++) {
    if (isfinite(time[i]) && isfinite(flux[i])) n_valid++;
  }
  out->n_valid = n_valid;
  if (n_valid == 0) return WT_OK;

  double *vt = (double *)malloc(n_valid * sizeof(double));
  double *vf = (double *)malloc(n_valid * sizeof(double));
  unsigned char *vm = (unsigned char *)malloc(n_valid * sizeof(unsigned char));
  size_t *oidx = (size_t *)malloc(n_valid * sizeof(size_t));
  if (!vt || !vf || !vm || !oidx) {
    free(vt); free(vf); free(vm); free(oidx);
    return WT_ERR_MEM;
  }

  size_t k = 0;
  int unsorted = 0;
  for (size_t i = 0; i < n; i++) {
    if (isfinite(time[i]) && isfinite(flux[i])) {
      if (k > 0 && time[i] < vt[k - 1]) unsorted = 1;
      vt[k] = time[i];
      vf[k] = flux[i];
      vm[k] = mask ? (mask[i] ? 1 : 0) : 1;
      oidx[k] = i;
      k++;
    }
  }

  if (unsorted) {
    size_t *perm = (size_t *)malloc(n_valid * sizeof(size_t));
    size_t *tmp = (size_t *)malloc(n_valid * sizeof(size_t));
    double *st = (double *)malloc(n_valid * sizeof(double));
    double *sf = (double *)malloc(n_valid * sizeof(double));
    unsigned char *sm = (unsigned char *)malloc(n_valid * sizeof(unsigned char));
    size_t *so = (size_t *)malloc(n_valid * sizeof(size_t));
    if (!perm || !tmp || !st || !sf || !sm || !so) {
      free(perm); free(tmp); free(st); free(sf); free(sm); free(so);
      free(vt); free(vf); free(vm); free(oidx);
      return WT_ERR_MEM;
    }
    for (size_t i = 0; i < n_valid; i++) perm[i] = i;
    merge_sort_idx(vt, perm, tmp, n_valid);
    for (size_t i = 0; i < n_valid; i++) {
      size_t p = perm[i];
      st[i] = vt[p];
      sf[i] = vf[p];
      sm[i] = vm[p];
      so[i] = oidx[p];
    }
    free(perm); free(tmp);
    free(vt); free(vf); free(vm); free(oidx);
    vt = st; vf = sf; vm = sm; oidx = so;
  }

  /* Gap splitting: matches wotan.gaps.get_gaps_indexes (diff(time) > break_tolerance). */
  size_t n_seg = 1;
  for (size_t i = 1; i < n_valid; i++) {
    if (vt[i] - vt[i - 1] > break_tolerance) n_seg++;
  }
  size_t *seg_off = (size_t *)malloc((n_seg + 1) * sizeof(size_t));
  if (!seg_off) {
    free(vt); free(vf); free(vm); free(oidx);
    return WT_ERR_MEM;
  }
  size_t s = 0;
  seg_off[s++] = 0;
  for (size_t i = 1; i < n_valid; i++) {
    if (vt[i] - vt[i - 1] > break_tolerance) seg_off[s++] = i;
  }
  seg_off[s] = n_valid;

  out->n_seg = n_seg;
  out->time = vt;
  out->flux = vf;
  out->mask = vm;
  out->orig_idx = oidx;
  out->seg_off = seg_off;
  return WT_OK;
}

/* ---------- Sorted sliding-window primitives (wotan/slider.py) ---------- */

static size_t lower_bound_double(const double *buf, size_t n, double val) {
  size_t lo = 0, hi = n;
  while (lo < hi) {
    size_t mid = lo + ((hi - lo) >> 1);
    if (buf[mid] < val) lo = mid + 1;
    else hi = mid;
  }
  return lo;
}

static size_t buf_insert(double *buf, size_t n, double val) {
  size_t pos = lower_bound_double(buf, n, val);
  if (pos < n) memmove(buf + pos + 1, buf + pos, (n - pos) * sizeof(double));
  buf[pos] = val;
  return n + 1;
}

static size_t buf_remove(double *buf, size_t n, double val) {
  size_t pos = lower_bound_double(buf, n, val);
  if (pos + 1 < n) memmove(buf + pos, buf + pos + 1, (n - pos - 1) * sizeof(double));
  return n - 1;
}

static void buf_replace(double *buf, size_t n, double old_val, double new_val) {
  size_t k = lower_bound_double(buf, n, old_val);
  if (new_val >= old_val) {
    while (k + 1 < n && buf[k + 1] < new_val) {
      buf[k] = buf[k + 1];
      k++;
    }
  } else {
    while (k > 0 && buf[k - 1] > new_val) {
      buf[k] = buf[k - 1];
      k--;
    }
  }
  buf[k] = new_val;
}

/* Exact port of wotan.slider._median_mad_sorted: O(log n) median and MAD of sorted s[0..n-1]. */
static void median_mad_sorted(const double *s, size_t n, double *med_out, double *mad_out) {
  double med = (n & 1u) ? s[n / 2] : 0.5 * (s[n / 2 - 1] + s[n / 2]);
  *med_out = med;

  int64_t r = (int64_t)lower_bound_double(s, n, med);
  int64_t ni = (int64_t)n;
  int64_t na = r;
  int64_t nb = ni - r;
  int64_t K = (ni - 1) / 2 + 1;
  int64_t lo = (K - nb > 0) ? (K - nb) : 0;
  int64_t hi = (K < na) ? K : na;
  const double inf = (double)INFINITY;
  double v1 = 0.0, v2 = 0.0;

  while (lo <= hi) {
    int64_t i = lo + ((hi - lo) >> 1);
    int64_t j = K - i;
    double a_left  = (i > 0)  ? (med - s[r - i])     : -inf;
    double a_right = (i < na) ? (med - s[r - 1 - i]) :  inf;
    double b_left  = (j > 0)  ? (s[r + j - 1] - med) : -inf;
    double b_right = (j < nb) ? (s[r + j] - med)     :  inf;
    if (a_left > b_right) {
      hi = i - 1;
    } else if (b_left > a_right) {
      lo = i + 1;
    } else {
      v1 = (a_left > b_left) ? a_left : b_left;
      v2 = ((n & 1u) == 0u) ? ((a_right < b_right) ? a_right : b_right) : v1;
      break;
    }
  }
  *mad_out = 0.5 * (v1 + v2);
}

/* ---------- Location estimators (wotan/location_estimates.py) ---------- */

static double irls_step(const double *data, size_t n, double center, double cmad, int method) {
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
      if (dmad == 0.0) dmad = 1e-10;  /* avoid 0/0, matching wotan */
      if (fabs(dmad) >= WT_PI) continue;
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

static double location_iter_core(const double *data, size_t n, double med, double mad,
                                 double cval, int method) {
  double center = med;
  if (mad == 0.0) return center;

  double cmad = 1.0 / (cval * mad);
  double tol = WT_FTOL * mad;
  int n_iter = 0;

  while (n_iter < WT_MAX_ITER) {
    double c1 = irls_step(data, n, center, cmad, method);
    n_iter++;
    if (fabs(c1 - center) <= tol || n_iter >= WT_MAX_ITER) return c1;

    double c2 = irls_step(data, n, c1, cmad, method);
    n_iter++;
    if (fabs(c2 - c1) <= tol) return c2;

    double step1 = c1 - center;
    double step2 = c2 - c1;
    center = c2;
    /* Aitken extrapolation for biweight only (wotan location_iter_core). */
    if (method == WT_METHOD_BIWEIGHT && step1 != 0.0) {
      double rate = step2 / step1;
      if (rate > 0.0 && rate < 0.9) {
        center = c2 + step2 * rate / (1.0 - rate);
      }
    }
  }
  return center;
}

static double eval_hampelfilt(const double *data, size_t n, double med, double mad, double cval) {
  double thresh = cval * mad;
  double sum = 0.0;
  for (size_t j = 0; j < n; j++) {
    sum += (fabs(data[j] - med) >= thresh) ? med : data[j];
  }
  return sum / (double)n;
}

static double eval_huber_psi(const double *data, size_t n, double med, double mad, double cval) {
  if (mad == 0.0) return med;
  double inv_mad = 1.0 / mad;
  double a = 0.0;
  size_t b = 0;
  for (size_t j = 0; j < n; j++) {
    double y = (data[j] - med) * inv_mad;
    if (fabs(y) <= cval) b++;
    if (y > cval) y = cval;
    else if (y < -cval) y = -cval;
    a += y;
  }
  if (b == 0) return med;
  return med + mad * a / (double)b;
}

/* ---------- Segment slider (wotan/slider.py) ---------- */

static void compute_window_bounds(const double *time, size_t size, double half_window,
                                  size_t *idx_start, size_t *idx_end) {
  size_t lo = 0, hi = 0;
  for (size_t i = 0; i < size; i++) {
    double t_lo = time[i] - half_window;
    double t_hi = time[i] + half_window;
    while (lo < size && time[lo] < t_lo) lo++;
    while (hi < size && time[hi] < t_hi) hi++;
    idx_start[i] = lo;
    idx_end[i] = hi;
  }
}

static void sliding_chunk(const double *time, const double *flux, const unsigned char *mask,
                          const size_t *idx_start, const size_t *idx_end,
                          size_t i0, size_t i1, double low_t, double hi_t,
                          double cval, int method, double *buf, double *out) {
  size_t n = 0;
  int have_buf = 0;
  size_t cur_lo = 0, cur_hi = 0;

  for (size_t i = i0; i < i1; i++) {
    if (!(time[i] >= low_t && time[i] <= hi_t)) continue;
    size_t lo = idx_start[i];
    size_t hi = idx_end[i];
    if (!have_buf || lo >= cur_hi) {
      n = 0;
      for (size_t j = lo; j < hi; j++) {
        if (mask[j]) buf[n++] = flux[j];
      }
      heapsort_double(buf, n);
      have_buf = 1;
    } else {
      size_t j_out = cur_lo;
      size_t j_in = cur_hi;
      for (;;) {
        while (j_out < lo && !mask[j_out]) j_out++;
        while (j_in < hi && !mask[j_in]) j_in++;
        if (j_out < lo && j_in < hi) {
          buf_replace(buf, n, flux[j_out], flux[j_in]);
          j_out++;
          j_in++;
        } else if (j_out < lo) {
          n = buf_remove(buf, n, flux[j_out]);
          j_out++;
        } else if (j_in < hi) {
          n = buf_insert(buf, n, flux[j_in]);
          j_in++;
        } else {
          break;
        }
      }
    }
    cur_lo = lo;
    cur_hi = hi;

    if (n == 0) continue; /* stays NAN */
    if (method == WT_METHOD_MEDIAN) {
      out[i] = (n & 1u) ? buf[n / 2] : 0.5 * (buf[n / 2 - 1] + buf[n / 2]);
      continue;
    }
    double med, mad;
    median_mad_sorted(buf, n, &med, &mad);
    if (method == WT_METHOD_HAMPELFILT) {
      out[i] = eval_hampelfilt(buf, n, med, mad, cval);
    } else if (method == WT_METHOD_HUBER_PSI) {
      out[i] = eval_huber_psi(buf, n, med, mad, cval);
    } else if (mad == 0.0) {
      out[i] = med;
    } else {
      out[i] = location_iter_core(buf, n, med, mad, cval, method);
    }
  }
}

static int run_segment(const double *time, const double *flux, const unsigned char *mask,
                       size_t size, double window_length, double edge_cutoff,
                       double cval, int method, int allow_omp, double *out) {
  for (size_t i = 0; i < size; i++) out[i] = (double)NAN;
  if (size == 0) return WT_OK;

  double half_window = window_length * 0.5;
  double ec = (edge_cutoff > half_window) ? half_window : edge_cutoff;
  double low_t = time[0] + ec;
  double hi_t = time[size - 1] - ec;
  if (low_t > hi_t) return WT_OK;

  size_t *idx_start = (size_t *)malloc(size * sizeof(size_t));
  size_t *idx_end = (size_t *)malloc(size * sizeof(size_t));
  if (!idx_start || !idx_end) {
    free(idx_start);
    free(idx_end);
    return WT_ERR_MEM;
  }
  compute_window_bounds(time, size, half_window, idx_start, idx_end);

  if (method == WT_METHOD_MEAN) {
    /* Prefix sums relative to flux[0] for O(1) per point with low round-off. */
    double ref = flux[0];
    double *csum = (double *)malloc((size + 1) * sizeof(double));
    size_t *ccount = (size_t *)malloc((size + 1) * sizeof(size_t));
    if (!csum || !ccount) {
      free(csum); free(ccount);
      free(idx_start); free(idx_end);
      return WT_ERR_MEM;
    }
    csum[0] = 0.0;
    ccount[0] = 0;
    for (size_t j = 0; j < size; j++) {
      if (mask[j]) {
        csum[j + 1] = csum[j] + (flux[j] - ref);
        ccount[j + 1] = ccount[j] + 1;
      } else {
        csum[j + 1] = csum[j];
        ccount[j + 1] = ccount[j];
      }
    }
    for (size_t i = 0; i < size; i++) {
      if (time[i] >= low_t && time[i] <= hi_t) {
        size_t count = ccount[idx_end[i]] - ccount[idx_start[i]];
        if (count > 0) {
          out[i] = ref + (csum[idx_end[i]] - csum[idx_start[i]]) / (double)count;
        }
      }
    }
    free(csum);
    free(ccount);
    free(idx_start);
    free(idx_end);
    return WT_OK;
  }

  size_t max_window = 1;
  for (size_t i = 0; i < size; i++) {
    size_t w = idx_end[i] - idx_start[i];
    if (w > max_window) max_window = w;
  }

  size_t n_chunks = size / (4 * max_window);
  if (n_chunks < 1) n_chunks = 1;
  if (n_chunks > 256) n_chunks = 256;

  int err = WT_OK;
#ifdef _OPENMP
  if (allow_omp && n_chunks > 1 && !omp_in_parallel()) {
    #pragma omp parallel for schedule(dynamic)
    for (size_t c = 0; c < n_chunks; c++) {
      double *buf = (double *)malloc(max_window * sizeof(double));
      if (!buf) {
        #pragma omp atomic write
        err = WT_ERR_MEM;
        continue;
      }
      size_t i0 = (c * size) / n_chunks;
      size_t i1 = ((c + 1) * size) / n_chunks;
      sliding_chunk(time, flux, mask, idx_start, idx_end, i0, i1, low_t, hi_t,
                    cval, method, buf, out);
      free(buf);
    }
  } else
#else
  (void)allow_omp;
#endif
  {
    double *buf = (double *)malloc(max_window * sizeof(double));
    if (!buf) {
      err = WT_ERR_MEM;
    } else {
      sliding_chunk(time, flux, mask, idx_start, idx_end, 0, size, low_t, hi_t,
                    cval, method, buf, out);
      free(buf);
    }
  }

  free(idx_start);
  free(idx_end);
  return err;
}

/* ---------- Public API ---------- */

static int flatten_one(const double *time, const double *flux, const unsigned char *mask,
                       size_t n, double window_length, double edge_cutoff,
                       double bt, double cval, int method, int allow_omp, double *trend) {
  for (size_t i = 0; i < n; i++) trend[i] = (double)NAN;

  wt_prepared prep;
  int rc = wt_prepare(time, flux, mask, n, bt, &prep);
  if (rc != WT_OK) return rc;
  if (prep.n_valid == 0) {
    wt_prepared_free(&prep);
    return WT_OK;
  }

  double *seg_trend = (double *)malloc(prep.n_valid * sizeof(double));
  if (!seg_trend) {
    wt_prepared_free(&prep);
    return WT_ERR_MEM;
  }

  for (size_t s = 0; s < prep.n_seg; s++) {
    size_t s0 = prep.seg_off[s];
    size_t s1 = prep.seg_off[s + 1];
    rc = run_segment(prep.time + s0, prep.flux + s0, prep.mask + s0, s1 - s0,
                     window_length, edge_cutoff, cval, method, allow_omp, seg_trend + s0);
    if (rc != WT_OK) {
      free(seg_trend);
      wt_prepared_free(&prep);
      return rc;
    }
  }

  /* Scatter back to input order; wotan.flatten turns exact 0.0 trends into NaN. */
  for (size_t i = 0; i < prep.n_valid; i++) {
    double v = seg_trend[i];
    trend[prep.orig_idx[i]] = (v == 0.0) ? (double)NAN : v;
  }

  free(seg_trend);
  wt_prepared_free(&prep);
  return WT_OK;
}

int wt_flatten(const double *time, const double *flux, const unsigned char *mask, size_t n,
               double window_length, double edge_cutoff, double break_tolerance,
               double cval, int method, double *trend) {
  if (!time || !flux || !trend || n == 0) return WT_ERR_ARG;
  double bt = 0.0, eff_cval = 0.0;
  int rc = wt_resolve_params(window_length, edge_cutoff, break_tolerance, cval, method,
                             &bt, &eff_cval);
  if (rc != WT_OK) return rc;
  return flatten_one(time, flux, mask, n, window_length, edge_cutoff, bt, eff_cval,
                     method, 1, trend);
}

int wt_flatten_batch(const double *time, const double *flux, const unsigned char *mask,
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

  int first_err = WT_OK;
#ifdef _OPENMP
  #pragma omp parallel for schedule(dynamic)
#endif
  for (size_t s = 0; s < nstar; s++) {
    size_t a = offset[s];
    size_t b = offset[s + 1];
    if (b == a) continue;
    int r = flatten_one(time + a, flux + a, mask ? (mask + a) : NULL, b - a,
                        window_length, edge_cutoff, bt, eff_cval, method, 0, trend + a);
    if (r != WT_OK) {
#ifdef _OPENMP
      #pragma omp critical
#endif
      {
        if (first_err == WT_OK) first_err = r;
      }
    }
  }
  return first_err;
}
