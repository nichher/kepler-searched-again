{{COMMON}}

## Under review: the search (fold) and the plan for judging the pilot (files below)
`src/kfold.c` (CPU reference) and `src/kfold_cuda.cu` (GPU) reproduce NASA's fold mex
(`fold_periods.c` + `fold_time_series_algorithm.h`): fixed-point positions (40 fractional bits),
MES = sum(corr) / sqrt(sum(norm^2)), minSesInMesCount 3. `tools/kr_search.cu` builds the fold inputs
(whitening via `src/whiten.c`, NASA's de-emphasis weights, the pixel-dropout statistics), folds every
DR25 duration over NASA's period grid (`compute_search_periods.m`; DR25: 14 durations, rho 0.95,
superResolutionFactor 3, minimum period 0.5 d), and then runs repeated search passes: after a
detection with MES >= 7.1, every fold-input sample whose pulse overlaps a window of 1.5 x the
detected duration around each of its transits gets zero weight in every duration, and the search
repeats (an approximation of DR25's DV multiple-planet search, which removed the transits from the
flux, filled them and whitened again). Each pass prints a `tce` line with the number of events, the
largest single-event statistic and the MES without the largest event. NASA's TPS vetoes are not
ported. `tests/octave/pilot/stitch_dump.m` runs NASA's TPS through stitching and writes the inputs.
`FREEZE.md` fixes, before any result, what the 10,000-star pilot runs and how it will be judged;
`tools/analysis/pilot_recovery.py` implements its recovery rules against the DR25 TCE table.

## What to check
1. Fold equivalence with NASA's mex: positions, rounding, phase count, lag range, min-SES rule,
   float32 Kahan sums on the GPU vs NASA's arithmetic, ties, the period grid, epoch conversion.
2. The search passes: the masking window (in super-resolution samples, per duration), events before
   the first lag, the last partial period, interaction with de-emphasis zeros, stopping rule,
   whether a junk detection can block real ones, and anything that makes later passes report a
   signal that is an artefact of the masking itself.
3. The GPU code: races, integer overflow, block/grid limits, error handling, memory use when several
   processes share a GPU, and anything that makes it slow (it is the bottleneck: one block per
   trial period, ~1.8 million periods per star and pass).
4. FREEZE.md and pilot_recovery.py: is the recovery rule sound (period 0.1 %, transit windows
   overlapping, BKJD->MJD), does the script implement it exactly, and is anything in the plan
   ambiguous or open to choosing the analysis after seeing results?
End with the three issues you would fix first.
