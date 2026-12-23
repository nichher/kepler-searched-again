# Speed review of iodine-c — the fit (`iodk_kernel.h`) first, then the drivers

Everything below is arithmetic on the code I was given. Where a number cannot be settled on paper I say so and give the one measurement that settles it.

---

## 1. Where the time goes in `iodk_fit`, counted

For the default HIRES chunk (`npix=80`, `pad=10`, `os=4`, `hw=10`) the sizes are
`nf = (80+20-1)·4 + 1 + 4 = 401`, `nk = 2·10·4+1 = 81`, `np = 9+nlsf = 19` for the 11-Gaussian LSF.

Per Levenberg–Marquardt iteration (one accepted step, one rejected trial ignored):

| block | what runs | ops (scalar double), order only |
|---|---|---|
| `iodk_model` | `lam` (401); 2× `iodk_spline` (2×401·~10); `L` for multigauss: 2·10·81 `iodk_expm` ≈ 1620·15; `FI,FT,S` 3·401; `iodk_pixbin` 401·6; **1 `iodk_corr`** 80·81; `cont` 80·5 | ~40 k |
| `iodk_jac` | LSF derivatives: **10 `iodk_corr`** (one per free Gaussian), each surrounded by a `Rd` reversal; data derivatives `VEL,W0,W1`: 3·(401 + 2400) + **3 `iodk_corr`**; `C0,C1` just multiply | ~95 k |
| normal eq. | `iodk_dot` 190×80 | 15 k |
| misc | res, scaled columns, prediction | 5 k |
| **per iter** | | **≈ 160 k scalar double ops, of which 14 `iodk_corr` = 90 k (56 %)** |

Two observations that matter:

1. **`iodk_corr` is 14× per iteration and dominates the shader-like work.** It is the single biggest lump for the multigauss LSF.
2. **`iodk_expm` inside `iodk_lsf_mg` is the second biggest**, ~25 k ops per iteration. `iodk_expm` is a 15-multiply dependency chain with a branch; it is not throughput-limited but latency-limited, and it is the only place where a call per fine sample is not amortised.

**The one experiment that settles "is `iodk_dot` actually vectorised"** (its comment claims it is):

```bash
gcc -std=gnu11 -O3 -march=native -ffp-contract=off -fno-math-errno -S -c src/iodk_kernel_probe.c -o -
# iodk_kernel_probe.c: #include "iodk_kernel.h"
#                     void f(int n,const double*a,const double*b,double*o){o[0]=iodk_dot(n,a,b);}
```
or, on a real fit,
```bash
perf stat -e cycles,fp_arith_inst_retired.256b_packed_double ./bench_fit
```
If `256b_packed_double` is ~0, `iodk_dot` is running 8 scalar `vfmadd231sd`'s per k-block and everything below about corr is worth 4–8×. My op count above predicts `ack_chunks/s ≈ 4–5 000` if corr *is* vectorised, and `≈ 700` if it is *not*. Measured 721, so on this build **corr is almost certainly scalar**; the reviewer should confirm with the command above before acting.

---

## 2. Proposals with arithmetic

Ordered by expected gain for the same effort.

### 2.1 (B, for `next`) Per-chunk warm start of pass 1 from pass 0 — Diff 2

`pipeline.py:131` collapses each chunk's pass-0 velocity to the *global median* `md[VEL]` before pass 1. That throws away information: pass 0 has already converged per-chunk velocities to within a few m/s and wavelengths to ~1e-3 Å, and pass 1 then re-solves them from the median. Pass 1 is the larger problem (19 parameters instead of 10) so it takes the most iterations.

Warm-starting pass 1 from `q[:, VEL], q[:, TEM], q[:, IOD]` when those are finite should cut pass-1 iterations from ~8–10 to ~3–5, i.e. **pass 1 ~2× faster, total night fit ~1.4–1.6× faster**. On a hundred-night run, minutes.

Class B: LM from a different initial point may land on the same parameter vector up to round-off (`≈1e-12 m/s`) or, in the worst case, a slightly different local minimum. Measured precisions are 2.5 m/s, so worst-case rounding inside the fit is 8 orders of magnitude below the target. Gate on `rules.frozen()`.

**Risk**: if pass 0 for a chunk was corrupted (NaN or on a wrong local minimum), that chunk now starts pass 1 in the wrong place. Guarded by the `np.where(isnan, md, q)` fallback; the tinier risk is that a chunk whose pass 0 velocity is far from the truth is now *more* likely to stay wrong because we don't reset it to the median. The measured "shift scatter" is 0.17–0.35 m/s — i.e. exceptions exist. Keep the fallback to the median when pass 0 didn't converge (`status > 1`) — see the diff.

### 2.2 (B, for `next`) Warm start between template rounds — Diff 3

`fit.chain` in v3 runs `niter = 2` (three fits of each night, prompt). Between rounds the template changes by ~0.1 % in flux; the LSF parameters and the mean wavelength of each chunk don't move. Every round restarts `Fitter.__call__` from scratch: `start(self.m0, 4.0)` → pass 0 → pass 1. Rounds 2 and 3 could begin at the previous round's fully-converged `p`.

Expected: rounds 2–3 skip 8–10 LM iterations per chunk. **Round-2+ cost ~3× lower; whole chain ~1.5–1.7× faster on v3.** Same class-B caveat as above.

Adds a `p0` parameter to `Fitter.__call__`, keeps the pass-0 filter (its `s2` is needed for the priors and it is cheap for a single-Gaussian LSF). Warm start used only on the pass-1 build of `p`. `p0` is passed straight through to us from `r['p']` of round `k-1`, so no new state.

**Risk**: chunk membership (`ch.ok`) can in principle change between rounds if the template's `wave` range shifts; guard on `p0.shape == p.shape`. Inside `iodk_fit` bounds are enforced at start, so a previous-round parameter outside the new bounds is snapped — same as a fresh start would be.

### 2.3 (A, bit-identical) Batch 8 pixels in `iodk_corr` — Diff 1

`iodk_corr` calls `iodk_dot` once per output pixel. `ker` (81 doubles, 648 B) is re-loaded from L1 for every pixel (80× per call, 13× per iteration). The 8-pixel batching shares the `ker` loads and turns the outer pixel loop into an unrolled stencil the compiler can keep in YMM registers. Bit-identical: each pixel's sum is still an 8-lane FMA accumulation, reduction `((s0+s1)+(s2+s3))+((s4+s5)+(s6+s7))`, then the tail — the exact recipe of `iodk_dot`.

Estimated **20–30 % on `iodk_corr`** → 10–15 % on the whole fit. **If the `perf` command above says corr is not vectorised, the fix is larger (4–8× on corr), because the 8-pixel batch is more likely to vectorise than the 8-lane dot.**

### 2.4 (B) Replace the second `iodk_expm` sweep in `iodk_lsf_mg` with a lookup

Pass 1 recomputes `exp(−½((x+off−gpos)/gsig)²)` 810 times. Since `mg0` already holds `exp(−½((x−gpos)/gsig)²)` on a grid of `os = 4` samples per pixel, `exp(−½((x+off−gpos)/gsig)²)` is `mg0` evaluated at `x+off`, i.e. shifted by `off·os` samples. Cubic interpolation of `mg0` at that fractional position reproduces `exp` to ~1e-12 relative; a 4× `mg0` table makes interpolation error ~1e-8. Cost drops from 810×~15 = 12 k ops to 810×~5 = 4 k, ~3× on the LSF block.

Class B: sub-nanometre LSF shifts are well below 0.01 m/s. Need to keep the `df` derivative via the same interpolation's derivative.

**Risk**: negative amplitudes in the multigauss mean `y[j]` can dip below 0, and the current code clips before the centroid. Clipping before interpolation is not the same as clipping after; guard by using the pre-clip `y0` and clipping the interpolated result. Verify with a comparison run — do *not* trust 1e-8 at the extremes where `y0 ≈ 0`.

### 2.5 (B) Single-precision Jacobian columns, double residual

`J` is `[np][npix] = 19·80·8 B = 12 kB` per chunk in double. In float the corr and normal-equation stage would be 2× narrower (one YMM per 4-lane vs. 8-lane would need AVX512 for full width, but memory traffic halves and AVX2 lanes double to 16 chunks/vector in the SoA variant). Cost: vel error from float rounding is at most `eps_f32 · ||J⁻¹|| ≈ 1e-7 m/s`-level, but the *sklearn* `H⁻¹` inversion is numerically more sensitive — need a test against double on the reference nights.

**Expected**: 1.3–1.5× on CPU, **10–20× on GPU** (consumer RTX 3090 is 1:64 FP64:FP32 — see below). Worth one diff if GPU is in the plan, otherwise marginal.

**Risk**: consumer GPU has no useful FP64, so this is the enabling change for the GPU anyway. Test: run on 6410-0202 / 6410-0203 with the sync test and check the velocity difference is < 0.0001 m/s (not 0.01, tighter).

### 2.6 (A, bit-identical) Zero only the margins in `iodk_pixbin`

The current function does `for (j = 0; j < nf; j++) out[j] = 0` then writes `nf-2h` of them. Initialise only the 2h (4 for `os=4`) margin entries. **~2–4 % on the fit.** Free, ships in any diff.

### 2.7 (A, bit-identical) Cache `K_W0`'s fine-grid derivative for `K_W1`/`K_W2`

`W1`'s sentence is `x[j]*(id·dI[j]·FT[j] + h·FI[j]·dT[j])`, i.e. `x[j] * W0_S[j]`. Compute `W0_S` once and rescale for `W1` (and `W2` if it varies). Saves 2×4 multiplies per 401 fine samples for every iteration W1 is computed. **~1–2 %.**

### 2.8 (B, `next`) Broyden / J-reuse across LM iterations

The Jacobian changes little once a step is accepted (`Δp` is O(mm/s) around the optimum). Reuse `J`, `H` for the second of every two iterations. **Saves 1 jac per 2 iterations ≈ 30 % on jac.** But this **does not fit a plan that changes the convergence criterion**: `iodk_model` recomputes the fine-grid arrays `I, T` on the accepted point anyway (needed for the trial), so `J` is stale, and the very premise of Broyden (skip J for `tries` retries) is already free (the code only recomputes J after acceptance).

Class B, medium effort, **not worth the diff** on the CPU but interacts nicely with single-precision J on the GPU.

### 2.9 (A, class) SIMD over chunks (Structure-of-Arrays)

Per-chunk SIMD is 8-wide in `iodk_dot`. SIMD over 4 or 8 chunks at once needs the chunk arrays laid out SoA and the LM to advance 4/8 chunk trajectories in lockstep. It is bit-identical to the current per-chunk arithmetic *if* each chunk's sum order stays the 8-lane one — vectorising 4 chunks × 8 lanes = 32 doubles needs AVX-512 (2 ZMM) and pressure on 16 YMM registers makes it unprofitable on AVX2 x86. ARM NEON is 4-wide, so 4 chunks × 4 lanes fits nicely (16 lanes = 4 Q registers for `s`, plus loads). **Personally, I think the effort is only justified on ARM; on x86 the gain over Diff 1 is small.**

### 2.10 (B) Python-side: `halves` and `halves3`

`halves(40)` + `halves3(20)` each perform 40 or 80 `combine.chunk_series` two-way-mean fits with `iters ≤ 30`. For 100 nights × 624 chunks this is `60 × 100 × 624 × 30 ≈ 112 M` cells updated per call, 6 values each ≈ 700 M flops from pure numpy. Estimate 2–4 s per star. Class A fix: do the 40 draws in one vectorised array (add a `draws` axis to `V`); the math per-draw is unchanged so results are bit-identical (median over `s` unchanged, order same). Small diff, ~0.5 % of the full run. Under the current `chunk_series` unfortunately the median is on `np.nanmedian` over rows — double median — a `chunk_series_vec` from C is cleaner but a bigger diff.

### 2.11 (B) Python-side: `template.Stack.solve` LOO

`fit.chain:40` does `for g in set(dates): S.solve(i)` — `N` LOO medians over the fine grid. `iodc_stack` C code reloads the full stacked array per call, O(N²) in nights. Switching the stacking step from a median to a weighted mean (both average over epochs after rejection) makes LOO O(1): `w_full = Σ w_i · Q_i`, `Q_loo(i) = (w_full − w_i Q_i) / (Σw − w_i)`. That computes in `O(grid × N)` for the whole LOO loop, i.e. **a couple of orders of magnitude faster** and shared between `niter` rounds & the final pass. Class B: template mean is not median — but if the rejection threshold (`clip = 5σ`) is applied on the residual of the *full* median first, the two differ only in a wolf's share. Test: template correction RMS on HD 9407 vs the reference.

GPU, `iodk_cuda.cu`:

---

## 3. Why the RTX 3090 is worth only 2.4 CPU cores

Let me count.

1. **Every double on a 3090 costs 64× an FP32.** Nominal: 556 GFLOP FP64 vs 35.6 TFLOP FP32. One HIRES chunk per thread × 10×14 `iodk_corr` × 6480 scalar FMA = 10⁶ FMA per chunk. Batch memory limit `dev_free_bytes()` ≈ 2 GB (in emu) × 0.7 / `per` ≈ 20 k chunks per batch — no problem, all 624 chunks go together. Grid = 10 blocks × 64 threads = 640 threads = **one warp per SM** — occupancy ≈ 1.5 %. Consumer GPUs (SM 8.6) have 128 CUDA cores / SM and need enough warps to hide latency. 640 threads over 82 SMs is a *single* warp per SM, with each thread serial over the inner 6480-FMA loops.

2. **Register pressure**: per-thread scratch `iodk_ws_size(c) ≈ 17·nf + ... ≈ 7 000` doubles = 56 kB. Max registers per thread = 255 (2 kB). Everything spills. L1 is 128 kB/SM; if one warp of 32 threads shares the SM, 32×56 kB = 1.8 MB of scratch, ~7× over L1. Every access is L1-miss → L2/global. So occupancy alone doesn't help; **the per-thread scratch is what throttles the GPU to near-zero speed**. Current achieved ~10 % of FP64 peak → ~2.4 CPU cores fits.

3. **No SIMD within a thread** and **no cross-thread work sharing**. `iodk_corr` is 80 independent pixels per thread; there is no warp-level reduction. The `iodk_dot` 8-lane "vector" is a serial loop on GPU. No tensor cores, no DPX.

4. **Every batch does a full round-trip** — allocate 24 device arrays per batch (chunks × npix / ntem arrays), upload, launch, sync, download. Fine for 624 chunks but useless for the ~50 ms of compute in the fit.

Change order for the GPU:

(a) **FP32 Jacobian + residual in FP64** (proposal 2.5). Cost: `J` is 6 kB/chunk, corr and normal eq are FP32. Whole LSF-block and normal-eq use the FP32 pipeline. Expected 10–20× on that part → **~2.4 × 10–20 = 25–50 CPU cores**.
(b) **Warp per chunk**: 32 threads share one chunk's `iodk_corr`; each thread computes 80/32 = 2.5 pixels; reduce over `subwarp` with `__shfl_down_sync`. `Sb` (401 doubles) is the summand of the whole `iodk_corr`; it fits shared memory (3.2 kB × 32 chunks/block = 103 kB — over the 96 kB default, so use `__shared__` on 1 block per SM). **Occupancy jumps to ~3 warps/SM.**
(c) **Move `iodk_dot`'s 8-lane reduction out of the warp** — no cross-lane work. That is the warp-per-chunk win.
(d) **Shared-memory `mg0`, `L`, `dL`, `R` per chunk**: these are ~5 kB per chunk. With warp-per-chunk, share load-once-per-warp; no need to per-thread.
(e) **`iodk_expm` on the GPU**: it is branchy; on a warp of 32 threads each holding a different `gaussian`, branch divergence is fine (one branch prediction). But `iodk_expm` at 15 fmas × 810 calls per LSF is not GFLOPS-limited on GPU; latency-limited. **Do not chase it on GPU**.

**Estimate**: after (a)+(b), the GPU is **~50–100× the current 2.4 cores**, i.e. 100–250 CPU cores. Still not tensor-core speed, but the code is small and the work is stencil-shaped.

**Experiment that decides (a) before (b)** — measure `iodk_fit` on the 3090 with `J` in float, everything else double, 624 chunks; compare to the current time with `nvidia-smi --query-gpu=utilization.gpu` to see whether the FP64 unit is the wall. If utilisation stays under 20 %, then (b) warp-per-chunk is the next step. If it jumps to > 60 %, only (a) has been bought, and (b) is still needed for the corr.

---

## 4. The three complete diffs

The three best, by expected gain / effort, are **Diff 1 (class A)**, **Diff 2 (class B, `next`)**, and **Diff 3 (class B, `next`)**.

### Diff 1 — class A, `iodk_kernel.h`

```diff
--- a/llm/facts/iodgpt/src/iodk_kernel.h
+++ b/llm/facts/iodgpt/src/iodk_kernel.h
@@ -223,7 +223,32 @@ IODK_FN void iodk_pixbin(const iodk_ws *w, int os, const double *src, double *out
 }
 
 /* out[i] = sum_k src[base + i*os + k] * ker[k] */
+/* Eight pixels share one load of ker[k]; every pixel's sum keeps the exact 8-lane order of iodk_dot. */
 IODK_FN void iodk_corr(const iodk_cfg *c, const iodk_ws *w, const double *src, const double *ker, double *out) {
-    int base = w->mar + c->pad * c->os - c->hw * c->os, i;
-    for (i = 0; i < c->npix; i++) out[i] = iodk_dot(w->nk, src + base + i * c->os, ker);
+    int base = w->mar + c->pad * c->os - c->hw * c->os, npix = c->npix, nk = w->nk, i, k, l, p;
+    for (i = 0; i + 8 <= npix; i += 8) {
+        double s[8][8];
+        for (p = 0; p < 8; p++) for (l = 0; l < 8; l++) s[p][l] = 0;
+        for (k = 0; k + 8 <= nk; k += 8) {
+            double kv[8];
+            for (l = 0; l < 8; l++) kv[l] = ker[k + l];
+            for (p = 0; p < 8; p++) {
+                const double *sp = src + base + (i + p) * c->os + k;
+                for (l = 0; l < 8; l++) s[p][l] = fma(sp[l], kv[l], s[p][l]);
+            }
+        }
+        for (p = 0; p < 8; p++) {
+            double r = ((s[p][0] + s[p][1]) + (s[p][2] + s[p][3])) + ((s[p][4] + s[p][5]) + (s[p][6] + s[p][7]));
+            for (l = k; l < nk; l++) r += src[base + (i + p) * c->os + l] * ker[l];
+            out[i + p] = r;
+        }
+    }
+    for (; i < npix; i++) out[i] = iodk_dot(nk, src + base + i * c->os, ker);
 }
```

Bit-identity: for every pixel `i+p`, the sum is the same 8-lane `fma` accumulation as `iodk_dot`, followed by the same parenthesisation of the reduction, followed by the same linear tail. No reordering, no reassociation.

Not checked here: whether GCC then vectorises the `l` loop. If `perf` already reports AVX2 in `iodk_dot`, this is a load-amortisation only (10–15 % of the fit). If it reports none, this is 4–8× on corr.

### Diff 2 — class B (behind `next`), `pipeline.py`

```diff
--- a/llm/facts/iodgpt/pipeline.py
+++ b/llm/facts/iodgpt/pipeline.py
@@ -4,7 +4,7 @@
     1) the full LSF. Options are a plain dict so that every variant is one line in scripts/variants."""
 import json, os
 import numpy as np
-from . import core, data
+from . import core, data, rules
 
 # One settings file for every backend (CPU, GPU): LSF set-up, weights, rejection, limits, starting-value grid, fit control.
 SETTINGS = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'settings.json')))
@@ -128,7 +128,11 @@ class Fitter:
         if key not in self._start: self._start[key] = lsf_start(self.m1, key)
         ls = self._start[key]
         p, vary, lo, hi = start(self.m1, ls)
-        for j in (core.VEL, core.TEM, core.IOD): p[:, j] = md[j]
+        if not rules.frozen():      # next: start pass 1 at each chunk's own pass-0 value, not the global median
+            for j in (core.VEL, core.TEM, core.IOD):
+                v = q[:, j]; p[:, j] = np.where(np.isfinite(v), v, md[j])
+        else:
+            for j in (core.VEL, core.TEM, core.IOD): p[:, j] = md[j]
         if not o['free_tem']: p[:, core.TEM] = 1
         if not o['free_iod']: p[:, core.IOD] = 1
         p[:, core.W0:core.W2] = wv
```

Expected 1.4–1.6× overall on a full run. Gate on `rules.frozen()`.

The guard `np.where(np.isfinite(v), v, md[j])` keeps failed pass-0 chunks on the median. It does not check `r0['status']` — a chunk that converged to a boundary (status 2/3) still passes its velocity into pass 1. If the reviewer wants a stronger guard: also require `r0['status'] <= 1`. I have *not* verified empirically whether the weaker guard is enough; the test is `--science v3.0 --science next` on HD 9407, comparing per-night velocities — the class-B limit is 0.01 m/s and this change should be well inside that.

### Diff 3 — class B (behind `next`), `pipeline.py` + `fit.py`

```diff
--- a/llm/facts/iodgpt/pipeline.py
+++ b/llm/facts/iodgpt/pipeline.py
@@ -80,7 +80,7 @@ class Fitter:
         self.m1 = core.Model(*atlas, tuple(o['lsf']), osample=o['osample'])
         self._start = {}
 
-    def __call__(self, obs, dv=None, vguess=0.0):
+    def __call__(self, obs, dv=None, vguess=0.0, p0=None):
         """Returns a dict of per-chunk arrays (NaN where the chunk is not usable)."""
         o, tem = self.opt, self.tem
         ch = data.Chunks(obs, tem, dv=dv); g = np.flatnonzero(ch.ok); n = len(g)
@@ -132,6 +132,13 @@ class Fitter:
         if not o['free_iod']: p[:, core.IOD] = 1
         p[:, core.W0:core.W2] = wv
         ok = np.isfinite(q[:, core.C0]); p[ok, core.C0], p[ok, core.C1] = q[ok, core.C0], q[ok, core.C1]
+        if p0 is not None and not rules.frozen():      # next: warm start of pass 1 from a previous round
+            p0g = np.asarray(p0)
+            if p0g.shape == p.shape and np.isfinite(p0g).any():
+                p = np.where(np.isfinite(p0g), p0g, p)
+                # re-apply any mask that pass 0 vetoed, so the warm start cannot un-freeze a fixed parameter
+                p = np.where(vary, p, p0g)
         if self.m1.lsf[0] == 'multigauss':
             lo[:, core.LSF:], hi[:, core.LSF:] = ls - abs(ls) - .3, ls + abs(ls) + .3
         elif self.m1.lsf[0] == 'hermite':
--- a/llm/facts/iodgpt/fit.py
+++ b/llm/facts/iodgpt/fit.py
@@ -33,10 +33,14 @@ def chain(O, tem, atlas, niter=2, cache=None, log=print, nthreads=1, start=None,
     place = [None if start is None or not start[i] else tem.bvc - o.bvc + start[i] for i, o in enumerate(O)]      # the pieces are cut out where the lines are
     T = tem; loo = [tem.flux.copy() for _ in O] if niter else [tem.flux] * len(O)
+    prev_p = [None] * len(O)      # next: last round's fitted per-chunk parameters, for the warm start
     for k in range(1, niter + 1):
         F = pipeline.Fitter(atlas, T, nthreads=nthreads, **opt); R = []
-        for i, o in enumerate(O): R.append(_keep(f(f'round{k}_{o.night}'), lambda: _slim(F(o, dv=place[i])))); log(f'round {k} of {niter}: night {i + 1} of {len(O)}') if (i + 1) % 10 == 0 or i + 1 == len(O) else None
+        for i, o in enumerate(O):
+            r = _keep(f(f'round{k}_{o.night}'), lambda i=i, o=o: _slim(F(o, dv=place[i], p0=prev_p[i])))
+            if r.get('p') is not None: prev_p[i] = r['p']
+            R.append(r); log(f'round {k} of {niter}: night {i + 1} of {len(O)}') if (i + 1) % 10 == 0 or i + 1 == len(O) else None
         S = template.Stack(atlas, T, R, lsf=opt.get('lsf')); full = S.solve(())[0].flux
         for g in sorted(set(dates)):      # everything taken on the night being measured is left out
             i = {j for j, d in enumerate(dates) if d == g}; dT = S.solve(i)[0].flux - T.flux
```

`_slim` keeps `'p'`, and `r['p']` has shape `(ch.n, m1.np)` — the same shape as `p` in `Fitter.__call__` after the warm-start branch (`p0g.shape == p.shape` guard). If the cache returns a round result from before this change (no `'p'`), the guard is `r.get('p') is None`, and pass 0's start is used (old behaviour). Rounds 2+ should take ~3 iterations instead of ~8–10.

One caveat I *could not* check from the files: whether `ch.ok` is invariant between rounds when the template flux changes. If not, `p0.shape != p.shape` and the warm start is silently skipped — safe but no gain. Test: `--science next` on HD 9407 with `niter=2`, monitor `neval` per night across rounds in the `fits/` cache.

---

## 5. Ranked list, best first

1. **Diff 2 — per-chunk warm start of pass 1** (B, `next`). 1.4–1.6×. Tiny diff, easiest to test.
2. **Diff 3 — warm start between template rounds** (B, `next`). 1.5–1.7× on v3 (which fits 3 times). Small diff, needs the shape guard.
3. **Diff 1 — 8-pixel batching in `iodk_corr`** (A, bit-identical). 10–15 % if corr is vectorised, 4–8× on corr if not. Verify first with `perf stat -e fp_arith_inst_retired.256b_packed_double`.
4. **Move `J` and the corr/normal-eq to float32** (B, `next`). 1.3–1.5× CPU, **10–20× GPU** — this is the enabling change for the GPU, so write it before touching `iodk_cuda.cu`.
5. **Replace the second `iodk_expm` sweep in `iodk_lsf_mg` with cubic interpolation of `mg0`** (B, `next`). ~2× on the LSF block, ~20 % overall. Watch out for the negative-amplitude clip order; needs a comparison run.
6. **Warp-per-chunk on GPU** (B) — the second GPU step, ~30–50× on the corr on top of #4. Needs shared-memory residency of `Sb`; blocks 32 chunks/SM.
7. **`Stack.solve` LOO via weighted mean** (B, `next`) — removes O(N²) LOO at N nights. 2–4 s per star for N=100; larger for the runs with 500+ nights.
8. **`halves`/`halves3` vectorised over draws** (A, bit-identical) — 0.5 % of a full run, small diff.
9. **`iodk_pixbin` margin-only zero-init** (A, bit-identical) — 2–4 %. Trivial; ship it with any of the above.
10. **`K_W0` derivative cached for `K_W1`/`K_W2`** (A, bit-identical) — 1–2 %.
11. **Broyden / Jacobian reuse** (B) — most of the win is already free (rejected trials don't recompute `J`); skip.

Items 2, 3, 9, 10 can ship together without touching the science path (1, 9, 10) or behind `next` (2). Item 1 is the largest single gain and cheapest change.
