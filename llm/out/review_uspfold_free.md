**1. Drop-in replacement for CPU reference?**  
**No.** `kfg_fold_periods` uses float32 Kahan summation; the CPU reference uses float64. The two differ by up to ~2e-5 relative on *every* non-trivial rc==1 input (periods with >4096 transits), not just “float rounding” (~1e-7). The screening fold itself is bitwise-identical to CPU (verified by `fold_gpu_check` lines 68–70), but the new rc==1 fallback explicitly sacrifices that guarantee (“within 2e-5 of the CPU, not bitwise”, kfold_cuda_screen.cu:1041). For kr_search, any logic that assumes bitwise reproducibility (exact threshold comparisons, deterministic candidate selection, validation hashes) will see different values for ultra-short periods.

**2. Can rc==1 leave partial state / CUDA errors?**  
**No.** `certified_fold::run` returns 1 at line 814 during the *CPU-side* plan-construction loop (lines 801–836), before any `DeviceBuffer::allocate` (lines 902–907), kernel launches, or output writes (lines 970–977). All local `std::vector`/`DeviceBuffer` objects are destroyed cleanly. The subsequent `kfg_fold_periods` call starts from a clean state.

**3. `kernel_ms` on the new path?**  
**Sensible.** When rc==1, `certified_fold::run` returns early without touching `*kernel_ms` (line 1012 zeroes it, but line 814 returns before line 980). `kfg_fold_periods` then writes its own kernel elapsed time (kfold_cuda.cu:190). The reported time reflects the only GPU work actually done.

**4. Assumptions in kr_search.cu that could break?**  
**Likely yes.** The screening fold was required to be *bitwise* identical to CPU (fold_gpu_check.cu:69: “must equal the CPU reference’s bit for bit”). The rc==1 fallback is only ~2e-5 accurate. If kr_search uses exact float equality on MES thresholds, relies on bitwise-stable tie-breaking for per-pass winner selection, or validates against CPU bitwise, the new path will diverge. Without seeing kr_search.cu I cannot pinpoint the exact line, but the design contract has been weakened.

**5. Short-period test in fold_gpu_check.cu?**  
- **Reaches rc==1?** Yes. n=60000, P=8–20 samples. For P < 60000/4096 ≈ 14.6 samples, transits/phase m > 4096 → rc==1. The loop `P *= 1.003` from 8.0 covers ~197 periods in the rc==1 regime.  
- **Tolerance check bug?** The *formula* is correct (relative 2e-5 with 1.0 floor), but the test **does not check lags at all**. CPU `min_lag` is never requested (line 100 passes `NULL`), GPU `max_lag` (`l2`) and `min_lag` (`k2`) are computed but never compared. A tie-breaking regression in the rc==1 path would go undetected.

---

**Verified correct**  
- `certified_fold::run` returns rc==1 before any GPU allocation/launch (lines 812–815 vs 902+).  
- `kfg_fold_periods` skipped-period handling matches CPU: `nph==0` → MES=0, lag=-1 (kfold_cuda.cu:58, 65, 109–113).  
- Tie-breaking: both `certified_fold::Extrema::add` (lines 490–493, 497–499) and `kfg_fold_periods`’s `better_max/better_min` (lines 36–37) prefer smaller lag/index.  
- `min_ses` handling identical: phase valid iff `ns >= min_ses && den>0` (kfold_cuda.cu:79–80; certified_fold exact_phase line 469).  
- `kernel_ms` set by the kernel that actually runs (kfg_fold_periods line 190).  
- Short-period test does generate periods with m > MAX_EVENTS (P < 14.6 samples).
