#!/usr/bin/env python3
"""Batch speed: wotan (numba, one star at a time) vs the C port (wt_flatten_batch, OpenMP over stars) vs the
CUDA port (tools/wt_detrend_cuda --multi-star --bench) on NSTAR synthetic 4-year Kepler light curves.
Also checks CUDA output against C. Usage: wt_batch_bench.py [NSTAR]"""
import ctypes, os, subprocess, sys, time
import numpy as np, wotan
N = int(sys.argv[1]) if len(sys.argv) > 1 else 500
rng = np.random.default_rng(7)
ts, fs = [], []
for i in range(N):
    t = np.arange(0, 1461, 29.4 / 1440); t = t[(t < 300) | (t > 302)]
    f = 1 + 0.01 * np.sin(t / rng.uniform(3, 20)) + rng.normal(0, 2e-4, t.size)
    ts.append(t); fs.append(f)
off = np.zeros(N + 1, dtype=np.uintp); off[1:] = np.cumsum([t.size for t in ts])
T = np.concatenate(ts); F = np.concatenate(fs); npts = T.size
wotan.flatten(ts[0], fs[0], window_length=0.75)
t0 = time.perf_counter(); W = [wotan.flatten(t, f, window_length=0.75, return_trend=True)[1] for t, f in zip(ts, fs)]
tw = time.perf_counter() - t0
lib = ctypes.CDLL(os.path.abspath("libwt_slide.so")); P = ctypes.POINTER(ctypes.c_double)
tr = np.empty_like(F)
t0 = time.perf_counter()
r = lib.wt_flatten_batch(T.ctypes.data_as(P), F.ctypes.data_as(P), None, ctypes.c_size_t(N), off.ctypes.data_as(ctypes.c_void_p),
                         ctypes.c_double(0.75), ctypes.c_double(0.0), ctypes.c_double(-1.0), ctypes.c_double(-1.0), ctypes.c_int(1), tr.ctypes.data_as(P))
tc = time.perf_counter() - t0
assert r == 0, r
dW = max(np.nanmax(np.abs(tr[off[i]:off[i + 1]] / W[i] - 1)) for i in range(N))
print(f"{N} stars, {npts} points: wotan {tw:.2f}s ({npts/tw/1e6:.2f} Mpt/s); C batch {os.cpu_count()} threads {tc:.2f}s "
      f"({npts/tc/1e6:.2f} Mpt/s, {tw/tc:.1f}x); C vs wotan max rel {dW:.1e}", flush=True)
if os.path.exists("libwt_slide_cuda.so"):   # CUDA port through ctypes (no CSV round trip)
    cu = ctypes.CDLL(os.path.abspath("libwt_slide_cuda.so")); g = np.empty_like(F)
    def run():
        return cu.wt_flatten_batch_cuda(T.ctypes.data_as(P), F.ctypes.data_as(P), None, ctypes.c_size_t(N),
                   off.ctypes.data_as(ctypes.c_void_p), ctypes.c_double(0.75), ctypes.c_double(0.0),
                   ctypes.c_double(-1.0), ctypes.c_double(-1.0), ctypes.c_int(1), g.ctypes.data_as(P))
    r = run(); assert r == 0, r                       # warm-up (context creation)
    t0 = time.perf_counter(); r = run(); tg = time.perf_counter() - t0; assert r == 0, r
    d = np.nanmax(np.abs(g / tr - 1))
    print(f"CUDA batch {tg:.2f}s ({npts/tg/1e6:.2f} Mpt/s, {tw/tg:.1f}x wotan, {tc/tg:.1f}x C); CUDA vs C max rel {d:.1e}", flush=True)
