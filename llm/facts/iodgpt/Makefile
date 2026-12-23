CC ?= gcc
CXX ?= g++
PY ?= python3
CFLAGS ?= -std=gnu11 -O3 -march=native -ffp-contract=fast -fno-math-errno -fno-trapping-math -Wall -Wextra
# The shared kernel (src/iodk_kernel.h) is compiled with contraction OFF so that the CPU and GPU builds do the same arithmetic.
# fma() is called explicitly in one place; -mfma makes it one instruction on x86 (drop KARCH on other CPUs).
KARCH ?= -march=native
KFLAGS = -O3 $(KARCH) -ffp-contract=off -fno-math-errno -fno-trapping-math -Wall -Wextra -fPIC -shared
all: iodc/libiodc.so iodc/libioex.so iodc/libiodk_cpu.so iodc/libiodk_emu.so
iodc/libiodc.so: src/iodc.c src/iodc.h
	$(CC) $(CFLAGS) -fopenmp -fPIC -shared -o $@.tmp src/iodc.c -lm
	mv $@.tmp $@   # atomic: jobs that have the old library loaded keep it
# extraction of raw frames: contraction OFF, so that it gives the same numbers as the Python reference on every processor
iodc/libioex.so: src/ioex.c
	$(CC) -std=gnu11 $(KFLAGS) -o $@.tmp src/ioex.c -lm && mv $@.tmp $@
iodc/libiodk_cpu.so: src/iodk_cpu.c src/iodk_host.h src/iodk_kernel.h
	$(CC) -std=gnu11 $(KFLAGS) -fopenmp -o $@.tmp src/iodk_cpu.c -lm && mv $@.tmp $@
# the CUDA source compiled for the CPU: checks that the GPU path builds and gives the reference numbers without a GPU
iodc/libiodk_emu.so: src/iodk_cuda.cu src/iodk_host.h src/iodk_kernel.h
	$(CXX) -x c++ -DIODK_EMU $(KFLAGS) -o $@.tmp src/iodk_cuda.cu -lm && mv $@.tmp $@
# needs the CUDA toolkit
iodc/libiodk_cuda.so: src/iodk_cuda.cu src/iodk_host.h src/iodk_kernel.h
	nvcc -O3 -fmad=false -shared -Xcompiler -fPIC -o $@ src/iodk_cuda.cu
cuda: iodc/libiodk_cuda.so
# CPU build and CPU compile of the GPU path against the versioned reference (tests/ref/sync_v*.json); add BACKENDS=cpu,emu,cuda on a GPU machine
BACKENDS ?= cpu,emu
check-sync: all
	$(PY) -I tests/check_sync.py --backends $(BACKENDS)
test: all
	$(PY) -I tests/run.py
clean:
	rm -f iodc/libiodc.so iodc/libioex.so iodc/libiodk_*.so
.PHONY: all test clean cuda check-sync
