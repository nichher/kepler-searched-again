# Kepler TPS rewrite: reference kernels, NASA reference builds, and tests.
KEPLER_PIPELINE ?= third_party/kepler-pipeline
NASA_MEX   := $(KEPLER_PIPELINE)/source-code/matlab/tps/search/mex
NASA_MFILE := $(KEPLER_PIPELINE)/source-code/matlab/tps/search/mfiles
CC      ?= gcc
CFLAGS  ?= -O3 -march=native -fopenmp -Wall -Wextra -Wno-unused-parameter
B := build

PATCHED := compute_trial_transit_durations locate_strongest_statistics \
           fold_statistics_and_apply_vetoes collect_results_for_dawg_file

.PHONY: all test quick clean fixed mex check-nasa
all: check-nasa $(B)/test_kernel_equiv $(B)/test_regression_phase_count $(B)/test_api_edges $(B)/fold_real $(B)/asan_overflow_demo mex fixed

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

$(B)/test_api_edges: tests/c/test_api_edges.c src/kfold.c src/kfold.h | $(B)
	$(CC) -g -O1 -fopenmp -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer -Wall $< src/kfold.c -o $@ -lm

$(B)/fold_real: tools/fold_real.c $(B)/kfold.o $(NASA_OBJS)
	$(CC) $(CFLAGS) $< $(B)/kfold.o $(NASA_OBJS) -o $@ -lm

$(B)/asan_overflow_demo: tests/asan/asan_overflow_demo.c | $(B)
	$(CC) -g -O1 -fsanitize=address -fno-omit-frame-pointer -w -I$(NASA_MEX) $< -o $@ -lm

mex: | $(B)
	@command -v mkoctfile >/dev/null || { echo "mkoctfile missing (apt install octave-dev)"; exit 1; }
	@mkdir -p $(B)/mex
	cd $(B)/mex && for f in fold_phases find_ses_in_mes fold_periods median_filter moving_max; do \
	  [ -f $$f.mex ] || mkoctfile --mex -I$(abspath tests/octave/gate3b/mexcompat) -I$(abspath $(NASA_MEX)) -o $$f.mex $(abspath $(NASA_MEX))/$$f.c >/dev/null 2>&1; done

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
