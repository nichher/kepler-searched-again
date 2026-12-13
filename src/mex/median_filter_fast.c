/* median_filter_fast.c - drop-in replacement for NASA's tps/search/mex/median_filter.c that gives
 * the same output values in O(n log n) instead of O(n * window).
 *
 *   m = median_filter(x, windowSize)
 *
 * Semantics reproduced from NASA's mex as compiled by gcc/clang: the even-window "fix"
 * `windowSize = windowSize--;` is undefined behaviour and leaves the window unchanged, so output i
 * is element (W-1)/2 (0-based, ascending) of x[i-(W-1)/2 .. i-(W-1)/2+W-1], with samples outside
 * the signal taken as 0. Even windows therefore give the lower median of [i-W/2+1, i+W/2].
 * Inputs containing NaN fall back to NASA's quickselect loop, whose NaN behaviour is order-dependent.
 * Values are identical; the one thing that can differ is the sign of a zero output (NASA's quickselect
 * may return -0 where this returns +0). The two compare equal, and moving_circular_mad only uses the
 * output through abs() and ^-2, so no TPS result changes.
 */
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "mex.h"
#include "matrix.h"

#define SWAP(a, b) { double t = (a); (a) = (b); (b) = t; }

/* NASA's quickSelect (Devillard), used only for NaN input */
static double quick_select(double arr[], int n) {
  long low = 0, high = n - 1, median = (low + high) / 2, middle, ll, hh;
  for (;;) {
    if (high <= low) return arr[median];
    if (high == low + 1) {
      if (arr[low] > arr[high]) SWAP(arr[low], arr[high]);
      return arr[median];
    }
    middle = (low + high) / 2;
    if (arr[middle] > arr[high]) SWAP(arr[middle], arr[high]);
    if (arr[low] > arr[high]) SWAP(arr[low], arr[high]);
    if (arr[middle] > arr[low]) SWAP(arr[middle], arr[low]);
    SWAP(arr[middle], arr[low + 1]);
    ll = low + 1;
    hh = high;
    for (;;) {
      do ll++; while (arr[low] > arr[ll]);
      do hh--; while (arr[hh] > arr[low]);
      if (hh < ll) break;
      SWAP(arr[ll], arr[hh]);
    }
    SWAP(arr[low], arr[hh]);
    if (hh <= median) low = ll;
    if (hh >= median) high = hh - 1;
  }
}

static void slow_filter(const double *x, long n, int W, double *out) {
  double *w = mxCalloc((size_t)W, sizeof(double));
  for (long i = 0; i < n; i++) {
    for (long k = 0; k < W; k++) {
      long idx = i - (W - 1) / 2 + k;
      w[k] = (idx < 0 || idx >= n) ? 0.0 : x[idx];
    }
    out[i] = quick_select(w, W);
  }
  mxFree(w);
}

static uint64_t dkey(double v) {
  uint64_t u;
  if (v == 0.0) v = 0.0;   /* -0 and +0 are equal values; give them one key */
  memcpy(&u, &v, sizeof u);
  return (u >> 63) ? ~u : (u | 0x8000000000000000ULL);
}

static void fast_filter(const double *x, long n, int W, double *out) {
  long a = (W - 1) / 2, c = W - 1 - a, N = n + a + c;   /* zero-padded series z, length N */
  double *z = mxCalloc((size_t)N, sizeof(double));
  uint64_t *key = mxCalloc((size_t)N, sizeof(uint64_t)), *k2 = mxCalloc((size_t)N, sizeof(uint64_t));
  long *ord = mxCalloc((size_t)N, sizeof(long)), *o2 = mxCalloc((size_t)N, sizeof(long));
  long *rank = mxCalloc((size_t)N, sizeof(long));
  double *sorted = mxCalloc((size_t)N, sizeof(double));
  int *tree = mxCalloc((size_t)N + 1, sizeof(int));
  long *cnt = mxCalloc(65537, sizeof(long));
  for (long i = 0; i < n; i++) z[a + i] = x[i];
  for (long i = 0; i < N; i++) { key[i] = dkey(z[i]); ord[i] = i; }
  /* stable LSD radix sort, 4 x 16 bits */
  long *src = ord, *dst = o2;
  uint64_t *ks = key, *kd = k2;
  for (int pass = 0; pass < 4; pass++) {
    int sh = 16 * pass;
    memset(cnt, 0, 65537 * sizeof(long));
    for (long i = 0; i < N; i++) cnt[((ks[i] >> sh) & 0xFFFF) + 1]++;
    for (int d = 0; d < 65536; d++) cnt[d + 1] += cnt[d];
    for (long i = 0; i < N; i++) {
      long p = cnt[(ks[i] >> sh) & 0xFFFF]++;
      dst[p] = src[i]; kd[p] = ks[i];
    }
    long *t = src; src = dst; dst = t;
    uint64_t *u = ks; ks = kd; kd = u;
  }
  for (long r = 0; r < N; r++) { rank[src[r]] = r; sorted[r] = z[src[r]]; }
  long top = 1;
  while (top * 2 <= N) top *= 2;
  for (long j = 0; j < W; j++) for (long i = rank[j] + 1; i <= N; i += i & -i) tree[i]++;
  for (long i = 0; i < n; i++) {
    long pos = 0, rem = a + 1;   /* (a+1)-th smallest of z[i .. i+W-1] */
    for (long step = top; step > 0; step >>= 1) {
      long nx = pos + step;
      if (nx <= N && tree[nx] < rem) { pos = nx; rem -= tree[nx]; }
    }
    out[i] = sorted[pos];
    if (i + 1 < n) {
      for (long q = rank[i] + 1; q <= N; q += q & -q) tree[q]--;
      for (long q = rank[i + W] + 1; q <= N; q += q & -q) tree[q]++;
    }
  }
  mxFree(z); mxFree(key); mxFree(k2); mxFree(ord); mxFree(o2); mxFree(rank); mxFree(sorted);
  mxFree(tree); mxFree(cnt);
}

void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
  if ((nrhs != 2) || (nlhs != 1))
    mexErrMsgTxt("Incorrect number of parameters in call to median_filter.\n");
  mwSize nSamples = mxGetM(prhs[0]);
  int windowSize = mxGetScalar(prhs[1]);
  const double *x = mxGetPr(prhs[0]);
  if (windowSize >= (long)nSamples)
    mexErrMsgTxt("Window size of the median filter can't exceed the number of samples.\n");
  if (windowSize < 3)
    mexErrMsgTxt("Window size of the median filter must be larger than 2 samples.\n");
  plhs[0] = mxCreateDoubleMatrix(nSamples, 1, mxREAL);
  double *out = mxGetPr(plhs[0]);
  int has_nan = 0;
  for (mwSize i = 0; i < nSamples && !has_nan; i++) has_nan = isnan(x[i]);
  if (has_nan) slow_filter(x, (long)nSamples, windowSize, out);
  else fast_filter(x, (long)nSamples, windowSize, out);
}
