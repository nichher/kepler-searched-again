# Kepler TPS rewrite: reference kernels, NASA reference builds, and tests.
KEPLER_PIPELINE ?= third_party/kepler-pipeline
NASA_MEX   := $(KEPLER_PIPELINE)/source-code/matlab/tps/search/mex
NASA_MFILE := $(KEPLER_PIPELINE)/source-code/matlab/tps/search/mfiles
CC      ?= gcc
CFLAGS  ?= -O3 -march=native -fopenmp -Wall -Wextra -Wno-unused-parameter
B := build

PATCHED := compute_trial_transit_durations locate_strongest_statistics \
           fold_statistics_and_apply_vetoes collect_results_for_dawg_file

.PHONY: all test quick clean fixed mex mex-gpu check-nasa kbonus-mex
all: check-nasa $(B)/test_kernel_equiv $(B)/test_regression_phase_count $(B)/test_api_edges $(B)/test_gapskip $(B)/fold_real $(B)/asan_overflow_demo mex fixed whiten

check-nasa:
	@test -d $(NASA_MEX) || { echo "NASA code not found at $(KEPLER_PIPELINE). Run scripts/get_nasa_code.sh or set KEPLER_PIPELINE."; exit 1; }

$(B):
	mkdir -p $(B) $(B)/mex $(B)/fixed/matlab $(B)/fixed/original

$(B)/kfold.o: src/kfold.c src/kfold.h | $(B)
	$(CC) $(CFLAGS) -c $< -o $@

$(B)/nasa_%.o: ref/nasa_%.c | $(B)
	$(CC) -O2 -fopenmp -w -I$(NASA_MEX) -c $< -o $@   # -fopenmp as NASA built it (tps/search/mex/mexopts.sh)

NASA_OBJS := $(B)/nasa_fold_all.o $(B)/nasa_fold_phases.o $(B)/nasa_fold_one.o

$(B)/test_kernel_equiv: tests/c/test_kernel_equiv.c tests/c/synth.h $(B)/kfold.o $(NASA_OBJS)
	$(CC) $(CFLAGS) -Wno-unused $< $(B)/kfold.o $(NASA_OBJS) -o $@ -lm

$(B)/test_regression_phase_count: tests/c/test_regression_phase_count.c tests/c/synth.h $(B)/kfold.o
	$(CC) $(CFLAGS) $< $(B)/kfold.o -o $@ -lm

# gap skipping of the screening fold (src/kfold_gapskip.h): same accumulators bit for bit, CPU only
$(B)/test_gapskip: tests/c/test_gapskip.c src/kfold_gapskip.h | $(B)
	$(CC) -O2 -Wall -Wextra -ffp-contract=off $< -o $@ -lm

$(B)/test_api_edges: tests/c/test_api_edges.c src/kfold.c src/kfold.h | $(B)
	$(CC) -g -O1 -fopenmp -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer -Wall $< src/kfold.c -o $@ -lm

$(B)/fold_real: tools/fold_real.c $(B)/kfold.o $(NASA_OBJS)
	$(CC) $(CFLAGS) $< $(B)/kfold.o $(NASA_OBJS) -o $@ -lm

$(B)/asan_overflow_demo: tests/asan/asan_overflow_demo.c | $(B)
	$(CC) -g -O1 -fsanitize=address -fno-omit-frame-pointer -w -I$(NASA_MEX) $< -o $@ -lm

# Whitening port (needs FFTW3). No FMA contraction, so rounding stays close to Octave's.
WHITEN_CFLAGS := $(CFLAGS) -ffp-contract=off
FFTW_LIBS ?= -lfftw3
.PHONY: whiten kr_search_cpu
whiten: $(B)/whiten_units $(B)/whiten_golden

# kr_search with the CPU reference fold instead of CUDA (tests: tests/py/test_inj_mes_e2e.py; not for production)
CXX ?= g++
VETO_OBJS := $(B)/tpsveto.o $(B)/gapfill.o $(B)/octnum.o
kr_search_cpu: $(B)/kr_search_cpu
$(B)/kr_search_cpu: tools/kr_search.cu src/kfold.h src/whiten.h src/tpsveto.h $(B)/kfold.o $(B)/whiten.o $(VETO_OBJS)
	$(CXX) -O2 -fopenmp -DFOLD_CPU -DKR_TPSVETO -x c++ $< -x none $(B)/kfold.o $(B)/whiten.o $(VETO_OBJS) -o $@ $(FFTW_LIBS) -llapack -lblas -lm

# NASA TPS veto loop (KR_TPS_VETO=1, src/tpsveto.c, docs/tps_veto.md): the veto port plus the gap-filling port it calls.
# GPU builds: add -DKR_TPSVETO and these objects (+ -llapack -lblas) to the nvcc line to get the option.
# unit tests of the veto port (no fold): make test-tpsveto
.PHONY: test-tpsveto
test-tpsveto: $(B)/test_tpsveto
	./$(B)/test_tpsveto
$(B)/test_tpsveto: tests/c/test_tpsveto.c $(VETO_OBJS) $(B)/whiten.o $(B)/kfold.o
	$(CC) -O2 -Wall $< $(VETO_OBJS) $(B)/whiten.o $(B)/kfold.o -o $@ $(FFTW_LIBS) -llapack -lblas -fopenmp -lm
$(B)/tpsveto.o: src/tpsveto.c src/tpsveto.h src/whiten.h src/gapfill.h src/kfold.h | $(B)
	$(CC) -O2 -ffp-contract=off -std=gnu11 -Wall -c $< -o $@
$(B)/gapfill.o: src/gapfill.c src/gapfill.h src/octnum.h | $(B)
	$(CC) -O2 -ffp-contract=off -std=gnu11 -c $< -o $@
$(B)/octnum.o: src/octnum.c src/octnum.h src/octnum_tinv.inc | $(B)
	$(CC) -O2 -ffp-contract=off -std=gnu11 -c $< -o $@

$(B)/whiten.o: src/whiten.c src/whiten.h | $(B)
	$(CC) $(WHITEN_CFLAGS) -c $< -o $@

$(B)/whiten_units: tools/whiten_units.c $(B)/whiten.o
	$(CC) $(WHITEN_CFLAGS) $< $(B)/whiten.o -o $@ $(FFTW_LIBS) -lm

$(B)/whiten_golden: tools/whiten_golden.c $(B)/whiten.o
	$(CC) $(WHITEN_CFLAGS) $< $(B)/whiten.o -o $@ $(FFTW_LIBS) -lm

mex: | $(B)
	@command -v mkoctfile >/dev/null || { echo "mkoctfile missing (apt install octave-dev)"; exit 1; }
	@mkdir -p $(B)/mex
	# GCC 14+ makes NASA's int32-output-via-mxGetPr (moving_max.c, harmless) an error: keep it a warning
	cd $(B)/mex && for f in fold_phases find_ses_in_mes fold_periods median_filter moving_max; do \
	  [ -f $$f.mex ] || CFLAGS="$$(mkoctfile -p CFLAGS) -Wno-error=incompatible-pointer-types" mkoctfile --mex -I$(abspath tests/octave/gate3b/mexcompat) -I$(abspath $(NASA_MEX)) -o $$f.mex $(abspath $(NASA_MEX))/$$f.c >/dev/null 2>&1; done
	@mkdir -p $(B)/mex_fast
	cd $(B)/mex && { [ median_filter_fast.mex -nt $(abspath src/mex/median_filter_fast.c) ] || \
	  mkoctfile --mex -I$(abspath tests/octave/gate3b/mexcompat) -o median_filter_fast.mex $(abspath src/mex/median_filter_fast.c) >/dev/null; }
	cp $(B)/mex/median_filter_fast.mex $(B)/mex_fast/median_filter.mex

# GPU drop-in for NASA's fold_periods mex (KR_GPU_FOLD=1, tests/octave/kr_paths.m): NASA's full TPS in
# Octave (vetoes, feature removal, multi-planet search unmodified) with the fold on our GPU kernels.
# NASA's own fold is kept as fold_periods_nasa.mex (fallback for inputs kfold cannot take).
CUDA_HOME ?= /usr/local/cuda
mex-gpu: mex | $(B)
	@mkdir -p $(B)/mex_gpu
	cp $(B)/mex/fold_periods.mex $(B)/mex_gpu/fold_periods_nasa.mex
	cd $(B)/mex_gpu && nvcc -O3 -std=c++17 -arch=native -Xcompiler -fPIC,-fopenmp -c $(abspath src/kfold_cuda.cu) -o kfold_cuda.o \
	  && nvcc -O3 -std=c++17 -arch=native -Xcompiler -fPIC,-fopenmp -c $(abspath src/kfold_cuda_screen.cu) -o kfold_cuda_screen.o \
	  && gcc -O3 -march=native -fPIC -fopenmp -c $(abspath src/kfold.c) -o kfold.o \
	  && mkoctfile --mex -I$(abspath tests/octave/gate3b/mexcompat) -o fold_periods.mex $(abspath src/mex/fold_periods_gpu.c) \
	     kfold_cuda.o kfold_cuda_screen.o kfold.o -L$(CUDA_HOME)/lib64 -lcudart -lgomp -lstdc++
	cd $(B)/mex_gpu && CFLAGS='-O2 -ffp-contract=off' mkoctfile --mex -o compute_periods_mex.mex $(abspath src/mex/compute_periods_mex.c)

# C port of NASA's TPS short-gap filling as a drop-in mex (KR_GAPFILL_MEX=1) + unit-test mex.
# fill_short_gaps_orig.m (NASA's m-file under a new name) is the mex's fallback and check reference.
GAPFILL_SRC = src/gapfill.c src/octnum.c
# CPU-only machines (laptop runner): NASA's own fold_periods (build/mex) plus the C period-grid mex the
# fast shims need; no CUDA.
mex-cpu: mex | $(B)
	@mkdir -p $(B)/mex_gpu
	rm -f $(B)/mex_gpu/fold_periods.mex
	cd $(B)/mex_gpu && CFLAGS='-O2 -ffp-contract=off' mkoctfile --mex -o compute_periods_mex.mex $(abspath src/mex/compute_periods_mex.c)

gapfill-mex: | $(B)
	@command -v mkoctfile >/dev/null || { echo "mkoctfile missing (apt install octave-dev)"; exit 1; }
	@mkdir -p $(B)/mex_gapfill
	sed '0,/fittedTrend\] = fill_short_gaps(/s//fittedTrend] = fill_short_gaps_orig(/' \
	  $(KEPLER_PIPELINE)/source-code/matlab/tps/search/mfiles/fill_short_gaps.m > $(B)/mex_gapfill/fill_short_gaps_orig.m
	grep -q 'fill_short_gaps_orig(' $(B)/mex_gapfill/fill_short_gaps_orig.m
	sed '0,/^identify_astrophysical_events(/s//identify_astrophysical_events_orig(/' \
	  $(KEPLER_PIPELINE)/source-code/matlab/dv/validate/mfiles/cotrending/identify_astrophysical_events.m \
	  > $(B)/mex_gapfill/identify_astrophysical_events_orig.m
	grep -q '^identify_astrophysical_events_orig(' $(B)/mex_gapfill/identify_astrophysical_events_orig.m
	cd $(B)/mex_gapfill && for m in fill_short_gaps gapfill_unit identify_astrophysical_events; do \
	  CFLAGS="-O2 -ffp-contract=off -std=gnu11" mkoctfile --mex -o $$m.mex $(abspath src/mex/$$m.c) \
	    $(addprefix $(abspath .)/,$(GAPFILL_SRC)) -lfftw3 -llapack -lblas || exit 1; done

# KBonus stretch goal (docs/background_stars.md): piecewise_robustfit_timeseries on the C port, in its own
# directory, put on the path only by KR_EXTRA_PATH (tests/octave/pilot/stitch_dump.m). Same modes as gapfill-mex.
kbonus-mex: | $(B)
	@mkdir -p $(B)/mex_kbonus
	sed 's/^\(\s*\)piecewise_robustfit_timeseries(timeSeries/\1piecewise_robustfit_timeseries_orig(timeSeries/' \
	  $(KEPLER_PIPELINE)/source-code/matlab/common/mfiles/stat_dsp/piecewise_robustfit_timeseries.m \
	  > $(B)/mex_kbonus/piecewise_robustfit_timeseries_orig.m
	grep -q '^\s*piecewise_robustfit_timeseries_orig(timeSeries' $(B)/mex_kbonus/piecewise_robustfit_timeseries_orig.m
	cd $(B)/mex_kbonus && CFLAGS="-O2 -ffp-contract=off -std=gnu11" mkoctfile --mex -o piecewise_robustfit_timeseries.mex \
	  $(abspath src/mex/piecewise_robustfit_timeseries.c) $(addprefix $(abspath .)/,$(GAPFILL_SRC)) -lfftw3 -llapack -lblas

# stitch_dump.m: NASA's list of trial durations under a new name, wrapped by
# tests/octave/pilot/shims/compute_trial_transit_durations.m (first duration only on request)
prefold-shims: | $(B)
	@mkdir -p $(B)/prefold_shims
	sed 's/= compute_trial_transit_durations(tpsModuleParameters)/= compute_trial_transit_durations_orig(tpsModuleParameters)/' \
	  $(KEPLER_PIPELINE)/source-code/matlab/tps/search/mfiles/compute_trial_transit_durations.m \
	  > $(B)/prefold_shims/compute_trial_transit_durations_orig.m
	grep -q 'compute_trial_transit_durations_orig(' $(B)/prefold_shims/compute_trial_transit_durations_orig.m

fixed: | $(B)
	@mkdir -p $(B)/fixed/matlab $(B)/fixed/original
	@for f in $(PATCHED); do cp $(NASA_MFILE)/$$f.m $(B)/fixed/original/$$f.m; \
	  cp $(NASA_MFILE)/$$f.m $(B)/fixed/matlab/$$f.m; \
	  patch -s $(B)/fixed/matlab/$$f.m < patches/$$f.patch; done

test: all
	KEPLER_PIPELINE=$(abspath $(KEPLER_PIPELINE)) ./scripts/run_tests.sh

quick: all
	KEPLER_PIPELINE=$(abspath $(KEPLER_PIPELINE)) STRIDE=600 ./scripts/run_tests.sh

clean:
	rm -rf $(B)
