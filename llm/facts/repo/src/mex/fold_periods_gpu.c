/* fold_periods_gpu.c: drop-in Octave/MATLAB mex for NASA's fold_periods (tps/search/mex/fold_periods.c)
 * that folds on the GPU with this project's kernels. Built as build/mex_gpu/fold_periods.mex (make mex-gpu)
 * and put first on the path by tests/octave/kr_paths.m when KR_GPU_FOLD=1, so NASA's TPS m-files
 * (locate_strongest_statistics, the veto loop, feature removal, multi-planet search) run unmodified.
 *
 * Same call as NASA's:
 *   [maxS, minS, maxLag, minLag, meanMes, validFrac, hist] = fold_periods(periods, corr, norm,
 *        deltaLag, minSesCount, histMin, histMax, histBin)
 * NASA squares norm in double and folds in double; kfold folds float32 corr and norm2 = (float)(norm^2)
 * with exact phase lags i*deltaLag (documented kfold design differences, FREEZE.md). Max/min MES and their
 * lags come from the certified screening fold (bit-identical to the kfold CPU reference). The three
 * diagnostics (meanMesEstimate, validPhaseSpaceFraction, mesHistogram) do not enter any detection or veto
 * decision; they are computed on the GPU (Kahan diagnostic fold) only when KR_MEX_DIAG=1, otherwise
 * returned as 0 (meanMes, hist) and -1 (validFrac). Inputs kfold cannot take (corr != 0 where norm == 0,
 * non-finite values, sizes outside its limits) or any GPU error -> NASA's own fold, renamed
 * fold_periods_nasa.mex, with a note on stderr.
 * GPU sharing between processes: KR_GPU_LOCK_DIR / KR_GPU_SLOTS as in kr_search (flock on slot files).
 * Handed to NASA's fold (MAI-2 review, 2026-12-14): periods or phase step outside kfold's fixed-point range
 * (instead of being clamped); a nonzero double that becomes 0 (or a finite one that becomes inf) in float;
 * invalid histogram parameters (non-finite, hbin <= 0, hmax < hmin, more than 1024 bins); any result beyond
 * NASA's +-1e7 initial extrema (NASA would return its sentinel there); a failed GPU slot lock or allocation.
 * Inputs that are not real full double vectors of equal length are rejected with an error, as NASA's own mex
 * cannot take them safely either. Known design difference kept: phases are lag = i * step in Q40 fixed point,
 * where NASA accumulates the lag in double (FREEZE.md). KR_MEX_DIAG=1 diagnostics are approximate (float
 * Kahan sums, zeros where NASA returns NaN); with it unset they are placeholders. MAI-2 traced all their uses
 * in NASA's TPS: stored and exported only, never read by a detection, veto or TCE value. */
#include "mex.h"
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <math.h>
#include <fcntl.h>
#include <unistd.h>
#include <sys/file.h>
#include <time.h>
static double now_s(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }
#include "../kfold.h"
#include "../kfold_cuda.h"

static int slot_fd = -1;
static int slot_acquire(void) {        /* 0 = held or no locking, -1 = cannot open a lock file */
  const char *dir = getenv("KR_GPU_LOCK_DIR");
  if (!dir || !*dir) return 0;
  int n = getenv("KR_GPU_SLOTS") ? atoi(getenv("KR_GPU_SLOTS")) : 1;
  if (n < 1) n = 1;
  char p[4096];
  for (;;) {
    for (int i = 0; i < n; i++) {
      snprintf(p, sizeof p, "%s/slot%d", dir, i);
      int fd = open(p, O_CREAT | O_RDWR, 0666);
      if (fd < 0) return -1;
      if (flock(fd, LOCK_EX | LOCK_NB) == 0) { slot_fd = fd; return 0; }
      close(fd);
    }
    usleep(20000);
  }
}
static void slot_release(void) {
  if (slot_fd >= 0) { flock(slot_fd, LOCK_UN); close(slot_fd); slot_fd = -1; }
}

static void nasa_fallback(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[], const char *why) {
  fprintf(stderr, "fold_periods_gpu: %s -> NASA fold_periods (n %zu, periods %zu)\n", why,
          mxGetM(prhs[1]) * mxGetN(prhs[1]), mxGetM(prhs[0]) * mxGetN(prhs[0]));
  if (mexCallMATLAB(nlhs, plhs, nrhs, (mxArray **)prhs, "fold_periods_nasa") != 0)
    mexErrMsgTxt("fold_periods_gpu: fallback fold_periods_nasa failed");
}

void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
  if (nrhs != 8) mexErrMsgTxt("Eight inputs required.");
  if (nlhs != 7) mexErrMsgTxt("Seven outputs required.");
  for (int i = 0; i < 8; i++)
    if (!mxIsDouble(prhs[i]) || mxIsComplex(prhs[i]) || mxIsSparse(prhs[i]))
      mexErrMsgTxt("fold_periods_gpu: inputs must be real full double");
  size_t nn = mxGetM(prhs[1]) * mxGetN(prhs[1]), npp = mxGetM(prhs[0]) * mxGetN(prhs[0]);
  if (mxGetM(prhs[2]) * mxGetN(prhs[2]) != nn) mexErrMsgTxt("fold_periods_gpu: corr and norm lengths differ");
  const double *per = mxGetPr(prhs[0]), *corr = mxGetPr(prhs[1]), *norm = mxGetPr(prhs[2]);
  double dlag = mxGetScalar(prhs[3]), minses = mxGetScalar(prhs[4]);
  double hmin = mxGetScalar(prhs[5]), hmax = mxGetScalar(prhs[6]), hbin = mxGetScalar(prhs[7]);
  const double qmax = (double)KF_MAX_N;     /* largest period / step kfold represents, in cadences */
  const char *why = NULL;
  int nb = 0;
  if (!isfinite(hmin) || !isfinite(hmax) || !isfinite(hbin) || !(hbin > 0) || hmax < hmin) why = "histogram parameters";
  else { double fb = floor((hmax - hmin) / hbin); if (!(fb <= 1024)) why = "more than 1024 histogram bins"; else nb = (int)fb; }
  if (!why && (nn == 0 || nn > (size_t)KF_MAX_N || npp == 0 || npp > (size_t)INT32_MAX)) why = "input sizes";
  if (!why && (!(dlag > 0) || !(dlag <= qmax))) why = "phase step outside kfold's range";
  if (!why && (minses != floor(minses) || minses < 1 || minses > 1e6)) why = "minSesCount";
  for (size_t i = 0; i < npp && !why; i++)
    if (!(per[i] > 0) || !(per[i] <= qmax)) why = "period outside kfold's range";
  if (why) { nasa_fallback(nlhs, plhs, nrhs, prhs, why); return; }
  int32_t n = (int32_t)nn, np = (int32_t)npp;
  int diag = getenv("KR_MEX_DIAG") && atoi(getenv("KR_MEX_DIAG"));
  float *cf = NULL, *nf = NULL, *mx = NULL, *mn = NULL, *me = NULL, *vf = NULL, *mx2 = NULL, *mn2 = NULL;
  kf_q *pq = NULL, *lx = NULL, *ln = NULL, *lx2 = NULL, *ln2 = NULL;
  double *hist = NULL;
  int rc = -1;
  cf = malloc(nn * sizeof(float)); nf = malloc(nn * sizeof(float)); pq = malloc(npp * sizeof(kf_q));
  mx = malloc(npp * sizeof(float)); mn = malloc(npp * sizeof(float));
  lx = malloc(npp * sizeof(kf_q)); ln = malloc(npp * sizeof(kf_q));
  if (!cf || !nf || !pq || !mx || !mn || !lx || !ln) { why = "host allocation"; goto done; }
  if (diag) {
    me = malloc(npp * sizeof(float)); vf = malloc(npp * sizeof(float));
    mx2 = malloc(npp * sizeof(float)); mn2 = malloc(npp * sizeof(float));
    lx2 = malloc(npp * sizeof(kf_q)); ln2 = malloc(npp * sizeof(kf_q));
    hist = calloc(nb > 0 ? (size_t)nb : 1, sizeof(double));
    if (!me || !vf || !mx2 || !mn2 || !lx2 || !ln2 || !hist) { why = "host allocation"; goto done; }
  }
  for (size_t i = 0; i < nn; i++) {
    double nsq = norm[i] * norm[i];                    /* NASA: power(norm, 2) in double */
    if (!isfinite(corr[i]) || !isfinite(nsq)) { why = "non-finite input"; goto done; }
    cf[i] = (float)corr[i]; nf[i] = (float)nsq;
    if (!isfinite(cf[i]) || !isfinite(nf[i]) || (corr[i] != 0 && cf[i] == 0) || (nsq != 0 && nf[i] == 0)) {
      why = "value not representable in float"; goto done;
    }
  }
  for (int32_t i = 0; i < np; i++) pq[i] = kf_to_q(per[i]);
  kf_q step = kf_to_q(dlag);
  if (kf_check_inputs(cf, nf, n) != 0) { why = "corr != 0 where norm == 0"; goto done; }
  for (int32_t i = 0; i < np; i++) if (!kf_params_ok(n, pq[i], step)) { why = "period/step rejected by kfold"; goto done; }
  {
    double tw = now_s();
    if (slot_acquire() != 0) { why = "GPU slot lock"; goto done; }
    double tg = now_s();
    rc = kfg_fold_periods_screen(cf, nf, n, pq, np, step, (int32_t)minses, mx, lx, mn, ln, NULL, NULL, NULL, NULL, NULL);
    if (rc == 0 && diag) {
      kf_hist_spec hs = { hmin, hmax, hbin, nb };
      rc = kfg_fold_periods(cf, nf, n, pq, np, step, (int32_t)minses, mx2, lx2, mn2, ln2, me, vf,
                            nb > 0 ? &hs : NULL, hist, NULL);
    }
    slot_release();
    if (getenv("KR_MEX_LOG")) fprintf(stderr, "fold_periods_gpu: n %d periods %d wait %.2f s fold %.2f s rc %d\n", n, np, tg - tw, now_s() - tg, rc);
  }
  if (rc != 0) { why = "GPU fold failed"; goto done; }
  for (int32_t i = 0; i < np; i++)
    if (mx[i] < -1e7f || mn[i] > 1e7f) { why = "MES beyond NASA's +-1e7 initial extrema"; rc = -1; goto done; }
  for (int k = 0; k < 6; k++) plhs[k] = mxCreateDoubleMatrix(npp, 1, mxREAL);
  plhs[6] = mxCreateDoubleMatrix(nb, 1, mxREAL);
  {
    double *o0 = mxGetPr(plhs[0]), *o1 = mxGetPr(plhs[1]), *o2 = mxGetPr(plhs[2]), *o3 = mxGetPr(plhs[3]);
    double *o4 = mxGetPr(plhs[4]), *o5 = mxGetPr(plhs[5]), *o6 = mxGetPr(plhs[6]);
    for (int32_t i = 0; i < np; i++) {
      o0[i] = mx[i]; o1[i] = mn[i];
      o2[i] = lx[i] < 0 ? -1.0 : kf_from_q(lx[i]);
      o3[i] = ln[i] < 0 ? -1.0 : kf_from_q(ln[i]);
      o4[i] = diag ? me[i] : 0.0;
      o5[i] = diag ? vf[i] : -1.0;
    }
    for (int b = 0; b < nb; b++) o6[b] = diag ? hist[b] : 0.0;
  }
done:
  free(cf); free(nf); free(pq); free(mx); free(mn); free(lx); free(ln);
  free(me); free(vf); free(mx2); free(mn2); free(lx2); free(ln2); free(hist);
  if (rc != 0) nasa_fallback(nlhs, plhs, nrhs, prhs, why ? why : "GPU fold failed");
}
