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
 * GPU sharing between processes: KR_GPU_LOCK_DIR / KR_GPU_SLOTS as in kr_search (flock on slot files). */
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
static void slot_acquire(void) {
  const char *dir = getenv("KR_GPU_LOCK_DIR");
  if (!dir || !*dir) return;
  int n = getenv("KR_GPU_SLOTS") ? atoi(getenv("KR_GPU_SLOTS")) : 1;
  if (n < 1) n = 1;
  char p[4096];
  for (;;) {
    for (int i = 0; i < n; i++) {
      snprintf(p, sizeof p, "%s/slot%d", dir, i);
      int fd = open(p, O_CREAT | O_RDWR, 0666);
      if (fd < 0) mexErrMsgTxt("fold_periods_gpu: cannot open GPU slot lock file");
      if (flock(fd, LOCK_EX | LOCK_NB) == 0) { slot_fd = fd; return; }
      close(fd);
    }
    usleep(20000);
  }
}
static void slot_release(void) {
  if (slot_fd >= 0) { flock(slot_fd, LOCK_UN); close(slot_fd); slot_fd = -1; }
}

static void nasa_fallback(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[], const char *why) {
  fprintf(stderr, "fold_periods_gpu: %s -> NASA fold_periods (n %zu, periods %zu)\n", why, mxGetM(prhs[1]) * mxGetN(prhs[1]), mxGetM(prhs[0]) * mxGetN(prhs[0]));
  if (mexCallMATLAB(nlhs, plhs, nrhs, (mxArray **)prhs, "fold_periods_nasa") != 0)
    mexErrMsgTxt("fold_periods_gpu: fallback fold_periods_nasa failed");
}

void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
  if (nrhs != 8) mexErrMsgTxt("Eight inputs required.");
  if (nlhs != 7) mexErrMsgTxt("Seven outputs required.");
  for (int i = 0; i < 8; i++)
    if (!mxIsDouble(prhs[i]) || mxIsComplex(prhs[i]) || mxIsSparse(prhs[i]))
      mexErrMsgTxt("fold_periods_gpu: inputs must be real full double");
  const double *per = mxGetPr(prhs[0]);
  int32_t np = (int32_t)(mxGetM(prhs[0]) * mxGetN(prhs[0]));
  size_t nn = mxGetM(prhs[1]) * mxGetN(prhs[1]);
  const double *corr = mxGetPr(prhs[1]), *norm = mxGetPr(prhs[2]);
  if (mxGetM(prhs[2]) * mxGetN(prhs[2]) != nn) mexErrMsgTxt("fold_periods_gpu: corr and norm lengths differ");
  double dlag = mxGetScalar(prhs[3]), minses = mxGetScalar(prhs[4]);
  double hmin = mxGetScalar(prhs[5]), hmax = mxGetScalar(prhs[6]), hbin = mxGetScalar(prhs[7]);
  int nb = (int)floor((hmax - hmin) / hbin);
  if (nb < 0) nb = 0;

  if (nn == 0 || nn > (size_t)KF_MAX_N || np <= 0 || !(dlag > 0) || minses != floor(minses) || minses < 1 || minses > 1e6) {
    nasa_fallback(nlhs, plhs, nrhs, prhs, "input outside kfold limits"); return;
  }
  int32_t n = (int32_t)nn;
  float *cf = (float *)malloc(nn * sizeof(float)), *nf = (float *)malloc(nn * sizeof(float));
  kf_q *pq = (kf_q *)malloc((size_t)np * sizeof(kf_q));
  if (!cf || !nf || !pq) mexErrMsgTxt("fold_periods_gpu: out of memory");
  int bad = 0;
  for (size_t i = 0; i < nn; i++) {
    double nsq = norm[i] * norm[i];                    /* NASA: power(norm, 2) in double */
    if (!isfinite(corr[i]) || !isfinite(nsq)) { bad = 1; break; }
    cf[i] = (float)corr[i]; nf[i] = (float)nsq;
  }
  for (int32_t i = 0; i < np && !bad; i++) {
    if (!(per[i] > 0) || !isfinite(per[i])) bad = 1; else pq[i] = kf_to_q(per[i]);
  }
  kf_q step = kf_to_q(dlag);
  if (!bad && kf_check_inputs(cf, nf, n) != 0) bad = 2;
  for (int32_t i = 0; i < np && !bad; i++) if (!kf_params_ok(n, pq[i], step)) bad = 3;
  if (bad) {
    free(cf); free(nf); free(pq);
    nasa_fallback(nlhs, plhs, nrhs, prhs, bad == 2 ? "corr != 0 where norm == 0" : "non-finite or out-of-range input");
    return;
  }

  float *mx = (float *)malloc((size_t)np * 4), *mn = (float *)malloc((size_t)np * 4);
  kf_q *lx = (kf_q *)malloc((size_t)np * 8), *ln = (kf_q *)malloc((size_t)np * 8);
  int diag = getenv("KR_MEX_DIAG") && atoi(getenv("KR_MEX_DIAG"));
  float *me = diag ? (float *)malloc((size_t)np * 4) : NULL, *vf = diag ? (float *)malloc((size_t)np * 4) : NULL;
  double *hist = diag && nb > 0 ? (double *)calloc((size_t)nb, 8) : NULL;
  kf_hist_spec hs = { hmin, hmax, hbin, nb };
  double tw = now_s();
  slot_acquire();
  double tg = now_s();
  int rc = kfg_fold_periods_screen(cf, nf, n, pq, np, step, (int32_t)minses, mx, lx, mn, ln,
                                   NULL, NULL, NULL, NULL, NULL);
  if (rc == 0 && diag) {
    float *mx2 = (float *)malloc((size_t)np * 4), *mn2 = (float *)malloc((size_t)np * 4);
    kf_q *lx2 = (kf_q *)malloc((size_t)np * 8), *ln2 = (kf_q *)malloc((size_t)np * 8);
    rc = kfg_fold_periods(cf, nf, n, pq, np, step, (int32_t)minses, mx2, lx2, mn2, ln2, me, vf,
                          nb > 0 ? &hs : NULL, hist, NULL);
    free(mx2); free(mn2); free(lx2); free(ln2);
  }
  slot_release();
  if (getenv("KR_MEX_LOG")) fprintf(stderr, "fold_periods_gpu: n %d periods %d wait %.2f s fold %.2f s rc %d\n", n, np, tg - tw, now_s() - tg, rc);
  free(cf); free(nf); free(pq);
  if (rc != 0) {
    free(mx); free(mn); free(lx); free(ln); free(me); free(vf); free(hist);
    nasa_fallback(nlhs, plhs, nrhs, prhs, "GPU fold failed"); return;
  }
  for (int k = 0; k < 6; k++) plhs[k] = mxCreateDoubleMatrix(np, 1, mxREAL);
  plhs[6] = mxCreateDoubleMatrix(nb, 1, mxREAL);
  double *o0 = mxGetPr(plhs[0]), *o1 = mxGetPr(plhs[1]), *o2 = mxGetPr(plhs[2]), *o3 = mxGetPr(plhs[3]);
  double *o4 = mxGetPr(plhs[4]), *o5 = mxGetPr(plhs[5]), *o6 = mxGetPr(plhs[6]);
  for (int32_t i = 0; i < np; i++) {
    o0[i] = mx[i]; o1[i] = mn[i];
    o2[i] = lx[i] < 0 ? -1.0 : kf_from_q(lx[i]);
    o3[i] = ln[i] < 0 ? -1.0 : kf_from_q(ln[i]);
    o4[i] = diag ? me[i] : 0.0;
    o5[i] = diag ? vf[i] : -1.0;
  }
  for (int b = 0; b < nb; b++) o6[b] = hist ? hist[b] : 0.0;
  free(mx); free(mn); free(lx); free(ln); free(me); free(vf); free(hist);
}
