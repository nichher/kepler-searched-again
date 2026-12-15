/* kfold_cuda: GPU version of kf_fold_periods. Same arguments and semantics (see kfold.h),
 * plus kernel_ms (kernel time, may be NULL). Returns 0, or -1 on bad parameters / CUDA error. */
#ifndef KFOLD_CUDA_H
#define KFOLD_CUDA_H
#include "kfold.h"
#ifdef __cplusplus
extern "C" {
#endif
int kfg_fold_periods(const float *corr, const float *norm2, int32_t n,
                     const kf_q *periods, int32_t n_periods, kf_q step, int32_t min_ses,
                     float *max_mes, kf_q *max_lag, float *min_mes, kf_q *min_lag,
                     float *mean_mes_est, float *valid_frac,
                     const kf_hist_spec *hs, double *hist, double *kernel_ms);
/* Same contract for max/min MES and lags (diagnostic outputs: CPU reference), certified FP16
   screening + exact FP64 refinement: src/kfold_cuda_screen.cu */
int kfg_fold_periods_screen(const float *corr, const float *norm2, int32_t n,
                            const kf_q *periods, int32_t n_periods, kf_q step, int32_t min_ses,
                            float *max_mes, kf_q *max_lag, float *min_mes, kf_q *min_lag,
                            float *mean_mes_est, float *valid_frac,
                            const kf_hist_spec *hs, double *hist, double *kernel_ms);
/* KR_SCREEN_TILE (period-tiled screen): batches screened tiled / untiled so far in this process */
void kfg_screen_tile_stats(long long *tiled, long long *untiled);

#ifdef __cplusplus
}
#endif
#endif
