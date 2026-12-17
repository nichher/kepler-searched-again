/* ASan demo: reproduce the fold_phases.c buffer overflow using NASA's unmodified
 * fold_time_series_algorithm.h, compiled the same way fold_phases.c does. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "fold_time_series.h"
#define FOLD_ONE_PERIOD_ALL_PHASES
#include "fold_time_series_algorithm.h"

int main(void) {
    double P = 95.583997561967408;   /* trial period from the DR25-style grid (2.5 h pulse) */
    double s = 0.76467198049574003;  /* phase step for 2.5 h pulse, rho = 0.95, superres 3 */
    int nCad = 3 * 71427;
    double *corr = calloc(nCad, sizeof *corr), *norm = calloc(nCad, sizeof *norm);
    for (int i = 0; i < nCad; i++) { corr[i] = 0.01 * (i % 7); norm[i] = 1.0; }

    /* exactly what fold_phases.c allocates for its two outputs */
    int nOut = (int)ceil(P / s);
    double *mes = malloc(nOut * sizeof *mes), *lag = malloc(nOut * sizeof *lag);
    printf("fold_phases.c allocates %d elements per output\n", nOut);

    fold_time_series(corr, norm, nCad, &P, 1, s, 3, 0, 0, 0, 0,
                     mes, NULL, NULL, NULL, NULL, lag,
                     NULL, NULL, NULL, NULL, NULL, NULL, NULL);
    printf("returned without detection\n");
    return 0;
}
