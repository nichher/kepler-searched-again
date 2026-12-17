/* API edge cases for kfold: bad parameters must be rejected without hanging or touching
 * memory out of bounds; all-gap data must give a zero (not NaN) histogram. Run under ASan. */
#include "../../src/kfold.h"
#include <math.h>
#include <stdio.h>
#include <string.h>

static int failures = 0;
#define CHECK(cond, ...) do { if (!(cond)) { failures++; printf("  FAIL: " __VA_ARGS__); printf("\n"); } } while (0)

int main(void)
{
    enum { N = 1000 };
    static float corr[N], norm2[N];
    for (int i = 0; i < N; i++) { norm2[i] = 1.0f; corr[i] = (i % 100 == 7) ? 5.0f : 0.1f; }
    int32_t idx[64]; float ses[64]; double mes;
    kf_q one = KF_ONE, P = kf_to_q(100.0), step = kf_to_q(0.5);

    /* find_ses: the reviewer's infinite loop / negative index cases */
    CHECK(kf_find_ses(corr, norm2, N, 0, 0, idx, ses, 64, &mes) == -1, "find_ses period 0 not rejected");
    CHECK(kf_find_ses(corr, norm2, N, -P, 0, idx, ses, 64, &mes) == -1, "find_ses negative period not rejected");
    CHECK(kf_find_ses(corr, norm2, N, P, -one, idx, ses, 64, &mes) == -1, "find_ses negative lag not rejected");
    CHECK(kf_find_ses(corr, norm2, 0, P, 0, idx, ses, 64, &mes) == -1, "find_ses n=0 not rejected");
    CHECK(kf_find_ses(corr, norm2, KF_MAX_N + 1, P, 0, idx, ses, 64, &mes) == -1, "find_ses n over limit not rejected");
    CHECK(kf_find_ses(corr, norm2, N, P, kf_to_q(7.0), idx, ses, 64, &mes) == 10, "find_ses normal case count");
    CHECK(fabs(mes - 50.0 / sqrt(10.0)) < 1e-4, "find_ses normal MES %.6f", mes);

    /* fold_phases */
    float m[512]; kf_q l[512];
    CHECK(kf_fold_phases(corr, norm2, N, 0, step, 3, m, l, 512) == -1, "fold_phases period 0 not rejected");
    CHECK(kf_fold_phases(corr, norm2, N, P, 0, 3, m, l, 512) == -1, "fold_phases step 0 not rejected");
    CHECK(kf_fold_phases(corr, norm2, N, P, step, 3, m, l, 10) == -1, "fold_phases cap not enforced");
    CHECK(kf_fold_phases(corr, norm2, N, P, step, 3, m, l, 512) == 200, "fold_phases normal count");

    /* fold_periods: bad histogram specs and bad step */
    kf_q pers[3] = { P, 0, -P };
    float mx[3], mn[3], me[3], vf[3]; kf_q lx[3], ln[3]; double h[10];
    kf_hist_spec bad_bins = {0, 10, 1, -1}, bad_width = {0, 10, 0, 10}, ok = {-10, 40, 5, 10};
    CHECK(kf_fold_periods(corr, norm2, N, pers, 3, step, 3, mx, lx, mn, ln, me, vf, &bad_bins, h) == -1, "negative n_bins accepted");
    CHECK(kf_fold_periods(corr, norm2, N, pers, 3, step, 3, mx, lx, mn, ln, me, vf, &bad_width, h) == -1, "zero bin width accepted");
    CHECK(kf_fold_periods(corr, norm2, N, pers, 3, 0, 3, mx, lx, mn, ln, me, vf, &ok, h) == -1, "zero step accepted");
    CHECK(kf_fold_periods(corr, norm2, N, pers, 3, step, 3, mx, lx, mn, ln, me, vf, &ok, h) == 0, "normal fold_periods failed");
    CHECK(fabs(mx[0] - (50.0 + 0.0) / sqrt(10.0)) < 0.5 || mx[0] > 10.0, "best MES at P=100 looks wrong (%.3f)", mx[0]);
    CHECK(lx[1] == -1 && lx[2] == -1 && vf[1] == -1.0f && mx[1] == 0.0f, "invalid periods not skipped cleanly");

    /* all-gap data: every MES is zero -> histogram must be zeros, not NaN */
    static float z[N];
    CHECK(kf_fold_periods(z, z, N, pers, 1, step, 3, mx, lx, mn, ln, me, vf, &ok, h) == 0, "all-gap fold failed");
    int nan_seen = 0; for (int b = 0; b < 10; b++) nan_seen |= (h[b] != h[b]) || h[b] != 0.0;
    CHECK(!nan_seen, "all-gap histogram is not all zeros");
    CHECK(mx[0] == 0.0f && vf[0] == 0.0f, "all-gap max MES %.3g / valid fraction %.3g", mx[0], vf[0]);

    /* huge MES (|MES| > 1e7, the reviewer's sentinel case) */
    static float big[N]; for (int i = 0; i < N; i++) big[i] = (i % 100 == 7) ? 1e9f : 0.0f;
    static float bn[N]; for (int i = 0; i < N; i++) bn[i] = (i % 100 == 7) ? 1.0f : 0.0f;
    CHECK(kf_fold_periods(big, bn, N, pers, 1, step, 3, mx, lx, mn, ln, me, vf, NULL, NULL) == 0, "big fold failed");
    CHECK(mx[0] > 1e8f && ((lx[0] + KF_HALF) >> KF_SHIFT) == 7, "MES above 1e7 lost (max %.3g, lag %.3f)", mx[0], kf_from_q(lx[0]));

    /* kf_to_q must not invoke undefined llround behaviour */
    CHECK(kf_to_q(1e300) > 0 && kf_to_q(-1e300) < 0 && kf_to_q(NAN) == 0, "kf_to_q out-of-range handling");

    printf("%s (%d failure%s)\n", failures ? "API EDGES: FAIL" : "API EDGES: PASS", failures, failures == 1 ? "" : "s");
    return failures != 0;
}
