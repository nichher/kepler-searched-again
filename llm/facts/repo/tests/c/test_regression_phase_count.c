/* Regression 1: phase-loop count (NASA bug: fold_phases buffer overrun / skipped phase).
 *
 * For every period of every full DR25 grid whose phase step is below one cadence
 * (pulses 1.5-3.0 h; at step == 1.0 NASA's running sum is exact), compare:
 *   allocated   ceil(P / step), as fold_phases.c sizes its output
 *   NASA        iterations of `for (lag = 0; lag < P; lag += step)` in double
 *   kfold       kf_num_phases(P, step)
 * Expected: NASA disagrees with the allocation somewhere (bug present in the original);
 * kfold never does. Exit status 0 means kfold passes and the original's bug reproduced. */
#include <stdio.h>
#include "../../src/kfold.h"
#include "synth.h"

static int64_t nasa_phase_count(double P, double step)
{
    int64_t k = 0;
    for (double lag = 0.0; lag < P; lag += step) k++;
    return k;
}

int main(void)
{
    const double durs[] = {1.5, 2.0, 2.5, 3.0};
    int32_t n = SY_N_LC * SY_SUPERRES;
    int64_t total = 0, nasa_over = 0, nasa_under = 0, kf_bad = 0;
    for (int di = 0; di < 4; di++) {
        sy_grid g = sy_dr25_grid(durs[di], n);
        kf_q sq = kf_to_q(g.step);
        int64_t over = 0, under = 0;
        for (int32_t i = 0; i < g.n; i++) {
            double P = g.periods[i];
            int64_t alloc = (int64_t)ceil(P / g.step);
            int64_t nasa = nasa_phase_count(P, g.step);
            int64_t kf = kf_num_phases(kf_to_q(P), sq);
            if (nasa > alloc) { over++; if (over <= 3) printf("  %.1f h: NASA overruns at P=%.15g (allocated %lld, writes %lld)\n", durs[di], P, (long long)alloc, (long long)nasa); }
            if (nasa < alloc) { under++; if (under <= 3) printf("  %.1f h: NASA skips a phase at P=%.15g (allocated %lld, writes %lld)\n", durs[di], P, (long long)alloc, (long long)nasa); }
            if (kf != alloc && fabs(P / g.step - floor(P / g.step + 0.5)) > 1e-9) kf_bad++;   /* kfold exact; may differ from double ceil only on a knife edge */
        }
        printf("%.1f h pulse: %d periods, NASA overruns %lld, skips %lld\n", durs[di], g.n, (long long)over, (long long)under);
        total += g.n; nasa_over += over; nasa_under += under;
        free(g.periods);
    }
    printf("\noriginal: %lld overrun(s) and %lld skipped phase(s) in %lld periods -> %s\n", (long long)nasa_over, (long long)nasa_under,
           (long long)total, (nasa_over + nasa_under) ? "FAIL (bug reproduced, expected)" : "no bug seen");
    printf("kfold:    %lld count error(s) -> %s\n", (long long)kf_bad, kf_bad ? "FAIL" : "PASS");
    return (kf_bad == 0 && nasa_over > 0) ? 0 : 1;
}
