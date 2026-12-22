Findings, most relevant first:

1. **SUSPECTED — stellar-template boundary is silently held flat; no template-coverage check.**  
   `iodk_kernel.h:236` checks atlas coverage over the whole padded fine grid, but there is no equivalent check that `q = lam/D` lies inside `[k->tx[0], k->tx[k->tn-1]]`. The template spline is then called with `hold=1` at `iodk_kernel.h:243`, so `iodk_spline` clamps to the endpoint and sets derivative to zero at `iodk_kernel.h:124-130`.  
   Concrete bad input: a chunk whose `twave` knots cover only the unpadded data pixels while `pad >= hw`, or where the trial velocity moves one edge of the fine grid outside the template knots. The convolution padding at that chunk edge then sees a constant stellar spectrum and zero template derivative instead of the true stellar/iodine product. The neighboring data pixels get biased residuals and the velocity fit can be pulled. This affects arbitrary line-rich chunks asymmetrically. Velocity error: **not estimated**; depends on how many edge pixels are used and can be several m/s to tens of m/s if the missing band reaches into the convolution support. It is marked SUSPECTED only because a caller could supply template knots already extended by the padding.

2. **CONFIRMED — zero-weight bad pixels still poison the cost if their flux is non-finite.**  
   `iodk_kernel.h:342-345` computes `(m[i] - k->flux[i]) * k->sw[i]` for every pixel without testing `sw[i] > 0`. The same happens in the final χ² at `iodk_kernel.h:503-507`. With a bad pixel represented as `flux[p] = NAN, sw[p] = 0`, the expression is `NAN * 0 = NAN`, so the initial cost fails `iodk_finite()` at `iodk_kernel.h:375-378`, and `done` replaces the chunk parameters and model by NaNs at `iodk_kernel.h:530-535`.  
   Concrete input: any otherwise valid chunk with one masked pixel `flux[p]=NAN, sw[p]=0`. Result: the chunk is rejected with `IODK_NAN` instead of being fitted. Velocity error: **not a velocity bias; no velocity is produced for that chunk**. A finite value such as `flux[p]=0, sw[p]=0` does not trigger it.

3. **CONFIRMED — CUDA one-past-the-end host read when copying an empty atlas-coefficient batch.**  
   `iodk_cuda.cu:109` sets `a0 = q.aoff[i0]` and `na = q.aoff[i0+m] - a0`; at `iodk_cuda.cu:117` it executes  
   `UP(B.ac, q.ac + a0, double, na > 0 ? na : 1);`.  
   If `na == 0` and `a0 == q.nac`, the source pointer `q.ac + a0` is one past the allocation made at `iodk_host.h:81`.  
   Concrete input: two chunks where the first has a valid atlas window, so `tot > 0`, and the second has `an[1] == 0` (e.g. invalid template or outside atlas); force a device batch of size one (`batch=1`, or the second batch starts at `i0=1`). Then `a0 == tot`, `na == 0`, and one double is read past the end of the host `q.ac` array during `cudaMemcpy`/`memcpy`. This is undefined behavior and may crash or make the memcpy fail; `B.ac` is unused for that chunk because `B->an[i] == 0`. Velocity error: **not estimated / no velocity if the copy fails**; it is an out-of-bounds read.

4. **CONFIRMED — CUDA device-memory estimate undercounts large atlas windows, causing spurious allocation failure and a CPU/GPU difference.**  
   `iodk_host.h:72-73` allows up to 8192 atlas knots, i.e. up to `4*(8192-1)=32764` doubles of spline coefficients per chunk. But the per-chunk budget at `iodk_cuda.cu:91-92` reserves only `4*1024` doubles for atlas coefficients, corresponding to about 1025 knots. The actual per-batch copy at `iodk_cuda.cu:117` copies `na` doubles, which can be much larger than the budget used to choose `batch` at `iodk_cuda.cu:93-97`.  
   Concrete input: a chunk window containing more than about 1025 atlas knots, with many chunks; the batch size is chosen too large, `cudaMalloc` can fail mid-batch, and `iodk_fit_many` returns `rc=-2` even though the CPU driver would fit it. Velocity error: **not estimated; no result is returned** for that GPU call. This is a CPU/CUDA operational difference, not a numerical velocity bias.

I did not find a confirmed error in the analytic derivatives of velocity/template/iodine/wavelength/continuum/LSF, in the Cholesky solve, in the Gauss/multi-Gaussian normalization, in the physical wavelength direction/half-pixel layout, or in double-precision accumulation. The LM active-bound indexing and damping also traced consistently.

The three findings I would fix first:

1. **Template coverage/edge handling** (`iodk_kernel.h:236,243`): reject or extend when `q` leaves `k->tx`; never silently hold constant inside the convolution support.  
   Test: build a noise-free synthetic chunk with known velocity, compare `ntem=npix` against the same input with template knots extended by `pad+hw` pixels. The recovered velocity must agree to much better than 0.1 m/s; currently the unextended case can show edge residual/velocity shift.

2. **Bad-pixel masking** (`iodk_kernel.h:342-345,503-507`): skip `sw[i] <= 0` pixels (and reject non-finite flux only when `sw[i] > 0`).  
   Test: set one pixel to `flux=NAN, sw=0` in an otherwise valid synthetic chunk. The fit should return `IODK_OK` and the same velocity as with that pixel absent; today it returns `IODK_NAN`.

3. **CUDA atlas-window accounting/copying** (`iodk_cuda.cu:91-94,109-117`): size the batch from the actual `na` for each window, and do not copy a dummy double from `q.ac + q.nac`.  
   Test: under `IODK_EMU` with AddressSanitizer, use two chunks with the second `an==0` and `batch==1`; ASan should flag the current one-past-end read at `q.ac + tot`. Also run a >1025-knot window with many chunks and confirm the GPU and CPU drivers both complete.
