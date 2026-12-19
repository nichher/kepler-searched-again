/* tpsveto.h - port of NASA Kepler TPS's per-detection vetoes (DR25, SOC 9.3) for the C/CUDA search.
 *
 * NASA sources (source-code/matlab/tps/search/mfiles): fold_statistics_and_apply_vetoes.m
 * (set_transit_candidate_status, compute_and_apply_vetoes, determine_planet_candidate_status),
 * compute_robust_statistic.m, compute_chisquare_veto.m, assess_pulse_train_validity.m,
 * generate_padded_transit_indicator.m, @superResolutionClass/generate_trial_transit_pulse_train.m and
 * compute_hires_statistics_components.m (time-domain part), common/.../@waveletClass/
 * adjust_wavelet_object_for_transits.m, augment_outlier_vectors.m, private/fill_outliers.m,
 * private/remove_median.m, compute_single_pulse_statistics_time_domain.m.
 *
 * One call evaluates one detection (trial duration, period, phase, MES) the way TPS does before it
 * accepts it as a planet candidate:
 *   1. the SES combined into the MES (find_ses_in_mes); fewer than minSesInMesCount nonzero -> veto
 *   2. assess_pulse_train_validity: exactly minSes transits and one of them >= 50 % de-emphasized -> veto
 *   3. robust statistic: in-transit cadences (padded by min(ceil(width/2), 4)) become outliers, are
 *      gap-filled (fill_short_gaps, per quarter, zero trend), the per-quarter median is removed and the
 *      whitening coefficients are re-estimated; the whitened transit model is robust-fitted (bisquare,
 *      no constant) to the whitened flux inside the transit windows; RS = sum(m f w) / sqrt(sum(m^2 w))
 *      must reach robustStatisticThreshold (6.8)
 *   4. chi-square: per transit, the whitened flux (other transits replaced by their fills) and the
 *      whitened single pulse over the transit's cadences give chi2 (P - 1 dof, Seader et al. 2015) and
 *      chiGof; MES / sqrt(chi2 / dof2) >= 7.0 and MES / sqrt(chiGof / dofGof) >= 6.8.
 * The bootstrap and maxSesInMes vetoes are off in DR25 (thresholds -1) and not ported.
 * Differences from NASA (see docs/tps_veto.md): fill_short_gaps' random noise comes from our own
 * generator (NASA: MATLAB's global randn state), so fills, and through the whitening coefficients RS
 * and chi2, differ slightly from run to run of NASA's own code anyway. */
#ifndef KR_TPSVETO_H
#define KR_TPSVETO_H
#include <stdint.h>
#include "whiten.h"
#include "gapfill.h"
#include "kfold.h"
#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
  const wh_ctx *ctx;
  const int *lab;              /* n quarter labels (-1 = no quarter) */
  int n;                       /* cadences */
  const double *flux;          /* n: the whitening input flux (dump flux.f64) */
  const unsigned char *out;    /* n: outlier indicators */
  const double *ofill;         /* one fill value per outlier, cadence order */
  int nf;
  gf_params gfp;               /* gap-fill parameters (DR25 defaults: tv_default_gf_params) */
  double cph;                  /* cadences per hour */
  double var_win_x;            /* varianceWindowLengthMultiplier (7) */
  double rs_thr, chi2_thr, gof_thr;   /* 6.8, 7.0, 6.8 */
  int minses;                  /* 3 */
  uint64_t seed;               /* fill noise generator seed (reset for every evaluation) */
  int force;                   /* compute RS and chi-square even after a failed step (NASA's forceChiSquareCalculation,
                                  used for its reported values when nothing passes); the verdict is unchanged */
} tv_star;

typedef struct {
  int nses;          /* SES positions folded into the MES */
  int ntr;           /* of them with nonzero SES (nTransits) */
  int stage;         /* 0: ntr < minSes; 1: fitSinglePulse; 2: RS computed; 3: chi-square computed; -1: error */
  int fit_single;
  double rs, chi2, chi2dof, gof, gofdof, chi2stat, gofstat;
  double max_ses;    /* largest SES in the MES, and its 0-based super-resolution index */
  int32_t max_ses_idx;
  int pass;          /* 1 when every veto passes (isPlanetACandidate, MES threshold aside) */
} tv_result;

void tv_default_gf_params(gf_params *p);

/* Evaluate one detection. dur_h: trial duration (hours); wc: n cadence de-emphasis weights of this
 * duration (convert_deemphasis_parameter_to_weight, with any removed features at 0); cf, nf2: the
 * de-emphasized super-resolution fold inputs (corr * w, norm^2 with 0 where w == 0; 3n samples);
 * period and lag in super-resolution cadences (kfold fixed point); mes: the folded MES.
 * Returns 0 (r filled; r->pass says whether it is a candidate) or -1 on an internal error. */
int tv_evaluate(const tv_star *S, double dur_h, const double *wc, const float *cf, const float *nf2,
                int64_t nsr, kf_q period, kf_q lag, double mes, tv_result *r);

#ifdef __cplusplus
}
#endif
#endif
