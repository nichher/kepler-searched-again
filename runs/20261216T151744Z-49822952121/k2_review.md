- **`tools/kr_search.cu` — `search_one`: early-return memory leaks.** Errors after input allocation bypass the batch cleanup. These include inconsistent inputs, invalid duration settings, whitening failures, invalid `KR_SES_PEAKS`, fold failures and rewhitening failures. A failed fold also leaks the current `per`, `pq`, `mx`, `mn`, and `lx`. Repeated failures can exhaust host memory and affect subsequent healthy stars. **Fix:** use a common cleanup path with zero-initialized ownership, including partially constructed arrays and loop temporaries.

- **`tools/kr_search.cu` — `read_f64`, `xmalloc`, `xcalloc`: process-wide exits.** A missing or short input file terminates the entire batch without `k2done` for the failing star or any subsequent star. Allocation failures likewise terminate the process. **Fix:** propagate recoverable errors through `search_one` and its cleanup path; explicitly handle fatal failures in the batch driver.

- **`tools/kr_search.cu` — `main`: empty `KR_DUMP_FOLD` bypasses rejection.** The batch guard checks for a nonempty value, but `search_one` tests only whether `getenv` returned non-NULL. `KR_DUMP_FOLD=""` therefore attempts writes to `/d01_corr.f32`, etc., potentially passing a NULL `FILE *` to `fwrite`. **Fix:** reject any defined `KR_DUMP_FOLD` in batch mode.

- **`tools/kr_search.cu` — `main`: missing directory accepted.** `--k2-batch 7.1` returns success without searching anything. **Fix:** change `argc < 3` to `argc < 4`.

- **`src/kfold_cuda_screen.cu` — `DeviceBuffer::take`, `CF_CUDA`, `launch_batch`: stale CUDA error across stars.** A failed `cudaMalloc` returns immediately without consuming the runtime's last-error state. A subsequent successful fold can encounter that previous error at its first `cudaGetLastError()` and incorrectly fail. **Fix:** consume reported recoverable CUDA errors before continuing to another star. Treat context-fatal CUDA errors separately; clearing the last-error state cannot recover them.

- **`src/kfold_cuda_screen.cu` — `DeviceBuffer::take`: unchecked `cudaFree`.** Growth discards the old pointer and capacity even if freeing fails, potentially losing ownership and masking the original error. **Fix:** check and propagate the free result before proceeding with growth.

- **`src/kfold_cuda_screen.cu` — `run`, screening/refinement kernels, `kfg_screen_reuse`: no other bug found.** Capacities are tracked in bytes, failed allocations leave the affected slot empty, and active ranges are initialized before consumption. Sparse/dense dispatch never requires stale entries, including when block size changes. Borrowed buffers/events survive local destructors, events are re-recorded, and explicit teardown occurs after the final call.

- **`tools/kr_search.cu`, `src/whiten.c` — `k2_ctx`, `search_one`, whitening functions: no bug found on successful paths.** Contexts are read-only after construction; FFT scratch and star-dependent arrays are separately allocated. The two layouts have independent ownership. Rewhitening and invalid-duration cleanup introduce no apparent double-free or use-after-free. Cached environment settings are constant across the batch.

- **Single-star Kepler path — no bug found.** With `g_batch == 0` and `g_reuse == nullptr`, the original context creation, GPU locking, per-call allocation and event ownership semantics remain intact.
