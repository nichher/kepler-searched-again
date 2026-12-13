/* Small deterministic CPU-vs-GPU cases for the API edges the big benchmark never hits:
 * empty requests, out-of-range periods, histogram argument checks, all-gap data, nph < block size,
 * exact ties (lags must match exactly), and a unique extremum. Exit 0 = all pass. */
#include "../src/kfold.h"
#include "../src/kfold_cuda.h"
#include <math.h>
#include <stdio.h>
#include <string.h>
static int fails = 0;
#define CHECK(c, ...) do { if (!(c)) { fails++; printf("  FAIL: " __VA_ARGS__); printf("\n"); } } while (0)
enum { N = 3000, NP = 5 };
static float corr[N], w2[N];
static void both(const char *name, const kf_q *P, int np, kf_q step, const kf_hist_spec *hs, int expect_rc)
{
    float m1[NP], n1[NP], e1[NP], v1[NP], m2[NP], n2[NP], e2[NP], v2[NP]; kf_q a1[NP], b1[NP], a2[NP], b2[NP];
    double h1[64] = {0}, h2[64] = {0};
    int r1 = kf_fold_periods(corr, w2, N, P, np, step, 3, m1, a1, n1, b1, e1, v1, hs, hs ? h1 : NULL);
    int r2 = kfg_fold_periods(corr, w2, N, P, np, step, 3, m2, a2, n2, b2, e2, v2, hs, hs ? h2 : NULL, NULL);
    CHECK(r1 == expect_rc && r2 == expect_rc, "%s: return codes cpu %d gpu %d, expected %d", name, r1, r2, expect_rc);
    if (r1 || r2) return;
    for (int i = 0; i < np; i++) {
        CHECK(fabsf(m1[i] - m2[i]) <= 1e-4f * fmaxf(1.f, fabsf(m1[i])) && fabsf(n1[i] - n2[i]) <= 1e-4f * fmaxf(1.f, fabsf(n1[i])),
              "%s p%d: MES cpu %g/%g gpu %g/%g", name, i, m1[i], n1[i], m2[i], n2[i]);
        CHECK(a1[i] == a2[i] && b1[i] == b2[i], "%s p%d: lags cpu %.4f/%.4f gpu %.4f/%.4f", name, i,
              kf_from_q(a1[i]), kf_from_q(b1[i]), kf_from_q(a2[i]), kf_from_q(b2[i]));
        CHECK(fabsf(v1[i] - v2[i]) < 1e-6f && fabsf(e1[i] - e2[i]) <= 1e-4f * fmaxf(1e-6f, fabsf(e1[i])),
              "%s p%d: valid %g/%g mean %g/%g", name, i, v1[i], v2[i], e1[i], e2[i]);
    }
    for (int b = 0; hs && b < hs->n_bins && b < 64; b++) CHECK(fabs(h1[b] - h2[b]) < 1e-9, "%s: hist bin %d %g vs %g", name, b, h1[b], h2[b]);
}
int main(void)
{
    kf_q step = kf_to_q(0.5), P[NP] = {kf_to_q(37.0), kf_to_q(100.0), kf_to_q(512.25), kf_to_q(7.5), kf_to_q(250.0)};
    kf_hist_spec hs = {-5, 20, 0.5, 40};
    /* unique extremum: one strong event every 100 samples on pseudo-random noise. (Values on a coarse
       grid such as multiples of 0.01 would make sums cancel exactly and create exact ties far more often
       than real data does; those are the documented float32 differences, not what this case tests.) */
    unsigned long long x = 88172645463325252ull;
    for (int i = 0; i < N; i++) {
        x ^= x << 13; x ^= x >> 7; x ^= x << 17;
        float u = (float)((x >> 11) * (1.0 / 9007199254740992.0)) * 2.0f - 1.0f;
        w2[i] = 0.8f + 0.4f * fabsf(u); corr[i] = (i % 100 == 17 ? 8.0f : 0.0f) + 0.3f * u;
    }
    both("unique extremum", P, NP, step, &hs, 0);
    for (int i = 0; i < N; i++) corr[i] = 1.0f;                       /* exact ties everywhere: lags must both be 0 */
    both("exact ties", P, NP, step, &hs, 0);
    for (int i = 0; i < N; i++) { corr[i] = 0.0f; w2[i] = 0.0f; }     /* all gaps */
    both("all gaps", P, NP, step, &hs, 0);
    for (int i = 0; i < N; i++) { corr[i] = (i % 37 == 3) ? 5.0f : 0.1f + 1e-3f * (float)i / N; w2[i] = (i % 400 < 300) ? 1.0f : 0.0f; }
    kf_q mixed[NP] = {kf_to_q(37.0), 0, -kf_to_q(5.0), KF_MAX_PERIOD + 1, kf_to_q(3.0)};
    both("mixed valid/invalid periods", mixed, NP, step, &hs, 0);
    both("empty request", P, 0, step, &hs, 0);
    kf_hist_spec zero_bins = {-5, 20, 0.5, 0}, nan_min = {NAN, 20, 0.5, 40}, zero_width = {-5, 20, 0.0, 40};
    both("zero bins", P, NP, step, &zero_bins, -1);
    both("NaN hist_min", P, NP, step, &nan_min, -1);
    both("zero bin width", P, NP, step, &zero_width, -1);
    both("no histogram", P, NP, step, NULL, 0);
    both("zero step", P, NP, 0, &hs, -1);
    float m; kf_q l;
    CHECK(kfg_fold_periods(NULL, NULL, 100, NULL, 0, step, 3, &m, &l, 0, 0, 0, 0, NULL, NULL, NULL) == 0, "empty request must not touch the data");
    kf_hist_spec big = {-5, 20, 0.01, 1025}; double hb[1025];
    CHECK(kfg_fold_periods(corr, w2, N, P, 1, step, 3, &m, &l, 0, 0, 0, 0, &big, hb, NULL) == -1, "more than 1024 bins must be refused on the GPU");
    printf("GPU EDGE CASES: %s (%d failure%s)\n", fails ? "FAIL" : "PASS", fails, fails == 1 ? "" : "s");
    return fails != 0;
}
