# Follow-up stages: wotan detrending and TLS (Dec 17, 2026)

Optional track beside the frozen v2 search. Nothing in `scripts/search_star.sh`, `tools/kr_search.cu`, `src/kfold_cuda.*`,
`src/whiten.*`, `src/gapfill.*`, `src/octnum.*`, `tests/` or `FREEZE.md` was touched.

## Stage 1: wotan sliding detrenders ported to C/OpenMP and CUDA

- Files: `src/wt_slide.[ch]` (C99 + OpenMP, single star and batch), `src/wt_slide_cuda.[ch]` (CUDA FP64 batch),
  `tools/wt_detrend.c`, `tools/wt_detrend_cuda.cu` (CLIs), `Makefile.wt`, `tests/golden/wt_golden.py`,
  `tests/golden/wt_independent.py`.
- Written by OpenRouter's `openrouter/auto-code` router (it routed to `google/gemini-4-neon`, $0.69), then built,
  fixed (two compile errors) and tested here. Methods: biweight, andrewsinewave, welsch, median, mean, hampelfilt,
  huber_psi, with wotan's gaps, edge cutoff, masks, NaNs and unsorted input.
- **Accuracy:** C matches wotan 2.1.2 to about 1e-15 relative on the golden set (7 methods x 6 cases) and on 30
  independent random light curves (identical NaN positions); a wrong cval fails as it should. CUDA matches C to
  about 1e-15 on the golden set and on 2,000 four-year stars.
- **Speed** (4-year, 29.4-min light curves, biweight, window 0.75 d):

| | 1 star, 2-core box | 2,000 stars, Vast 72-core + RTX 3090 |
|---|---|---|
| wotan (numba), one star after another | 12 ms | 211 s (0.7 M points/s) |
| C port, OpenMP over stars | 12 ms | 8.2 s (17.5 M points/s) |
| CUDA port, FP64 | - | 18.4 s (7.8 M points/s) |

  The C port is no faster than wotan per star; its batch gain comes from running stars in parallel, which wotan in a
  process pool would also get. The CUDA port is 2.2x slower than the C batch: consumer GPUs do FP64 at 1/64 speed.
  **Conclusion: detrending is not a bottleneck** (wotan alone does all ~170k stars in about 35 single-core minutes).
  Use wotan or the C batch; the CUDA port is correct but not worth running.

## Stage 2: TLS (transitleastsquares) - not ported

TLS 2.3.0 already ships a C/OpenMP backend (`c`) and a CUDA backend (`events-gpu`), so it was profiled instead.
Four synthetic 4-year stars with planted quadratic-limb-darkened transits (rp/rs 0.013-0.029, P 23-36 d):

| backend | machine | seconds per star | periods recovered |
|---|---|---|---|
| `numba` (original TLS kernel) | RunPod Xeon 8352V, 20 vCPU | 270-296 | 3/4 |
| `c` | same | 32-44 | 3/4 |
| `fused-pl` (TLS 2.3 default) | same | 12-24 | 3/4 |
| `events` | same | 14-20 | 3/4 |
| `events-gpu` | Vast RTX 3090 | 3.8 (7.4 first, compile) | 3/4 |

- All backends give the same best period and very similar SDE; the one miss (star 1, P 29.69 d) is found by none
  (all pick 6.499 d), so it is the data, not a backend.
- **Bug found (not in TLS):** `events-gpu` failed with `module 'numpy' has no attribute 'row_stack'`. The call is in
  numba-cuda 0.30.4 (`numba_cuda/numba/cuda/np/arrayobj.py:6859`, `overload(np.row_stack)` for numpy >= 2.0), which
  TLS's GPU backend imports; numpy 2.5 removed `row_stack`, and plain numba already guards the same line with
  `numpy_version < (2, 5)`. Already reported upstream as NVIDIA/numba-cuda issue #907 (fix proposed in numba-cuda PR
  #916); until it is released, pin `numpy<2.5` (as Apache Arrow and NeMo do). `tls_bench.py` aliases it to
  `numpy.vstack` instead, which gives the same result.
  `numpy.vstack`. Worth reporting upstream (hippke/tls).
- For a few hundred candidates, the CPU backends on free GitHub runners are enough (about 1 min per star on 4 cores).
  All ~170k stars on `events-gpu` would be about 180 RTX 3090 hours, roughly $30-36 on Vast.

## Still open

- TLS SDE is not on the scale of our MES. Any TLS cut needs its own threshold from the flipped-light-curve
  false-alarm test (TLS on real and flipped light curves of the same stars).
- Next: run TLS (`events` backend, free runners) on the surviving candidates and their flipped light curves.

## Cost

OpenRouter $0.69; RunPod about $0.36 (one RTX 4090 pod whose GPU failed `cuInit` and was used for CPU only, one RTX
3090 pod that never answered, deleted after 3 min); Vast about $0.40 (three RTX 3090 runs, one cancelled after a hang
in the first benchmark's CSV round trip). Total about $1.45.
