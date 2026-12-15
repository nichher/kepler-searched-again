# Local checks of src/mex/fold_periods_gpu.c without a GPU

Build the stand-in against the kfold CPU reference (`cpu_stub.c` replaces the two GPU entry points) and put
NASA's own fold next to it as `fold_periods_nasa.mex`:

    R=$PWD; mkdir -p /tmp/fm && cd /tmp/fm
    gcc -O2 -fPIC -fopenmp -I$R/src -c $R/tests/octave/foldmex/cpu_stub.c -o stub.o
    gcc -O2 -fPIC -fopenmp -c $R/src/kfold.c -o kfold.o
    mkoctfile --mex -I$R/tests/octave/gate3b/mexcompat -o fold_periods.mex $R/src/mex/fold_periods_gpu.c stub.o kfold.o -lgomp
    cp $R/build/mex/fold_periods.mex fold_periods_nasa.mex      # make mex
    octave-cli -q $R/tests/octave/foldmex/test_grid_vs_nasa.m
    octave-cli -q $R/tests/octave/foldmex/test_fallbacks.m      # last case (step 0) hangs NASA's fold: stop it

Results 2026-12-14 (after the MAI-2 review fixes):
- test_grid_vs_nasa (23,972 periods on a NASA-style grid, phase step 1): the best-phase lag is identical for
  every period; max MES differs by more than 1e-5 (relative) at 6 periods (0.025%), min lag at 2. Cause: a
  transit time exactly on a half cadence, where NASA's repeatedly added double rounds up and the Q40 value
  falls just below .5 (the documented phase-arithmetic design difference). Reported TCE values are unaffected:
  NASA's search refolds each candidate period with its own fold_phases mex, which is not replaced.
- test_fallbacks: tiny values (float underflow), a period beyond kfold's range, histogram bin 0, reversed
  histogram range and corr != 0 where norm == 0 all go to NASA's fold (with the reason on stderr); NASA's own
  fold then fails on the two histogram cases and never returns for phase step 0.
- One period, brute force in Octave, the stand-in and NASA's mex: identical MES and lag.
