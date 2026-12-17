/* Synthetic TPS fold inputs and DR25-style period grids, shared by the C tests.
 * The fold inputs are the correlation and squared-normalization time series that
 * TPS hands to its folding kernels, at 3x super-resolution. SES = corr / sqrt(norm2)
 * is unit-variance noise, with de-emphasized stretches (both arrays zero) and a few
 * injected transits.                                                             */
#ifndef SYNTH_H
#define SYNTH_H
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

#define SY_CAD_MIN   29.4243814          /* Kepler long cadence, minutes */
#define SY_SUPERRES  3
#define SY_N_LC      71427               /* ~Q1-Q17 long cadences */

static inline double sy_cph(void) { return 60.0 / SY_CAD_MIN; }
static inline double sy_cpd(void) { return sy_cph() * 24.0; }

static uint64_t sy_state = 88172645463325252ULL;
static inline double sy_uniform(void) {                 /* xorshift64*, deterministic */
    sy_state ^= sy_state >> 12; sy_state ^= sy_state << 25; sy_state ^= sy_state >> 27;
    return ((sy_state * 2685821657736338717ULL) >> 11) * (1.0 / 9007199254740992.0);
}
static inline double sy_gauss(void) {
    double u = sy_uniform() + 1e-300, v = sy_uniform();
    return sqrt(-2.0 * log(u)) * cos(2.0 * M_PI * v);
}

typedef struct {
    int32_t n;
    double *corr, *norm2;                 /* as NASA receives them (double) */
    float  *corrf, *norm2f;               /* float32 copies for kfold */
    double *corr_fd, *norm2_fd;           /* the float32 values promoted back to double */
} sy_data;

/* seed: changes the noise; planets: injected (period days, epoch days, SES per transit) */
static inline sy_data sy_make(uint64_t seed, int n_planets, const double (*planets)[3])
{
    sy_data d; int32_t n = SY_N_LC * SY_SUPERRES; d.n = n;
    sy_state = seed ? seed : 88172645463325252ULL;
    d.corr = malloc(n * sizeof(double)); d.norm2 = malloc(n * sizeof(double));
    d.corrf = malloc(n * sizeof(float)); d.norm2f = malloc(n * sizeof(float));
    d.corr_fd = malloc(n * sizeof(double)); d.norm2_fd = malloc(n * sizeof(double));
    for (int32_t i = 0; i < n; i++) {
        double s = 0.8 + 0.3 * sin(i / 7000.0) + 0.1 * sin(i / 613.0);     /* noise level drifts */
        d.norm2[i] = s * s;
        d.corr[i] = sy_gauss() * s;
    }
    /* de-emphasized stretches: quarter gaps, monthly downlinks, scattered single cadences */
    for (int q = 0; q < 17; q++) { int32_t g = q * (n / 17); for (int32_t i = g; i < g + 1800 && i < n; i++) d.corr[i] = d.norm2[i] = 0; }
    for (int m = 0; m < 50; m++) { int32_t g = (int32_t)(m * (n / 50.0)) + 900; for (int32_t i = g; i < g + 270 && i < n; i++) d.corr[i] = d.norm2[i] = 0; }
    for (int r = 0; r < 400; r++) { int32_t i = (int32_t)(sy_uniform() * n); d.corr[i] = d.norm2[i] = 0; }
    for (int p = 0; p < n_planets; p++) {
        double P = planets[p][0] * sy_cpd() * SY_SUPERRES, t0 = planets[p][1] * sy_cpd() * SY_SUPERRES;
        for (double t = t0; t < n; t += P) {
            int32_t k = (int32_t)floor(t + 0.5);
            for (int32_t j = k - 2; j <= k + 2; j++)                        /* SES bump ~5 samples wide */
                if (j >= 0 && j < n && d.norm2[j] > 0) d.corr[j] += planets[p][2] * sqrt(d.norm2[j]) * exp(-0.5 * (j - t) * (j - t) / 1.5);
        }
    }
    for (int32_t i = 0; i < n; i++) {
        d.corrf[i] = (float)d.corr[i]; d.norm2f[i] = (float)d.norm2[i];
        d.corr_fd[i] = d.corrf[i]; d.norm2_fd[i] = d.norm2f[i];
    }
    return d;
}

static inline void sy_free(sy_data *d) { free(d->corr); free(d->norm2); free(d->corrf); free(d->norm2f); free(d->corr_fd); free(d->norm2_fd); }

/* DR25 (SOC 9.3) TPS parameters: superResolutionFactor 3, searchPeriodStepControlFactor 0.95,
 * minSesInMesCount 3, maxDutyCycle 0.16, maxPeriodParameter 0.01696, minimumSearchPeriodInDays 0.5. */
typedef struct { double dur_h, step, *periods; int32_t n; } sy_grid;

/* Builds the full grid the way compute_search_periods.m does (same floating-point order),
 * in super-resolution cadences. */
static inline sy_grid sy_dr25_grid(double dur_h, int32_t n_superres)
{
    const double rho = 0.95, cph = sy_cph(), cpd = sy_cpd(), sr = SY_SUPERRES;
    double dur_cad = dur_h * cph * sr;
    double minP_days = fmax((dur_h / 24.0) / 0.16, 0.5);
    double maxP_days_param = pow((dur_h / 24.0) / 0.01696, 3);
    double maxP_days_data = (ceil(SY_N_LC / (3.0 - 1.0)) - 1.0) / cpd;   /* minSes = 3 */
    double minP = minP_days * cpd * sr, maxP = fmin(maxP_days_param, maxP_days_data) * cpd * sr;
    double maxSep = 4.0 * (1.0 - rho) * dur_cad;
    sy_grid g; g.dur_h = dur_h; g.step = fmin((1.0 - rho) * dur_cad, 1.0);
    int32_t cap = 1 << 20; g.periods = malloc(cap * sizeof(double)); g.n = 0;
    for (double P = minP; P <= maxP && g.n < cap;) {
        g.periods[g.n++] = P;
        double nT = ceil((double)n_superres / P), dP = fmin(maxSep / nT, 1.0);
        if (dP == 1.0 && P < ceil(P)) P = ceil(P); else P += dP;
        if (g.n == cap && P <= maxP) { fprintf(stderr, "sy_dr25_grid: period cap %d reached for %.1f h\n", cap, dur_h); exit(2); }
    }
    return g;
}

#endif
