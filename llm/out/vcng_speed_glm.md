Ideas, ranked at the end. Percentages are of whole-tool wall time on the PHerc-class scrolls at default settings; my confidence is stated per idea.

---

## 1. Overlap layer decoding with thinning (double-buffer the pass pipeline)

**Where:** `generate_part.new.cpp` lines 198–363. Today the loop is strictly serial per pass: construct `BinaryChunkLayer` (blosc/zstd + `pack`, recorded as `read_chunk`, ~27 % of time is library decode+write, most of it here), then the `omp parallel for` over slices, then next pass re-decodes. On 16–64 cores the decode phase uses at most `ioThreads` workers while the compute phase uses `slice_team_threads`; whichever is smaller idles the machine.

**Change:** decode layer for chunk *k+1* (or the next pass) on an IO team while the compute team thins chunk *k*.

```cpp
// before the chunk loop:
std::optional<vc::core::util::BinaryChunkLayer> pending;
std::optional<std::span<const int>> pendingSlices;
auto kick = [&](size_t ci, size_t passStart) {
    // decode in the background
    pending.emplace_async(input_array, dir, ci,
        std::span<const int>(local_slices_of(ci)).subspan(passStart),
        chunk_budget_bytes, io_threads, threshold);
};
```

Since `BinaryChunkLayer` is header-only and its constructor is already a fully parallel `omp parallel` region, wrap the constructor call in a `std::jthread`/`std::async` (not a nested OMP region — nesting teams inside a worker would oversubscribe). Concretely:

```cpp
struct Prefetch {
    std::jthread worker;
    std::unique_ptr<vc::core::util::BinaryChunkLayer> layer;
    std::exception_ptr error;
};
Prefetch next;
auto startPrefetch = [&](/*args*/) {
    next.worker = std::jthread([&](auto args_captured) {
        try { next.layer = std::make_unique<...BinaryChunkLayer>(args...); }
        catch (...) { next.error = std::current_exception(); }
    });
};
// consume:
next.worker.join();
if (next.error) std::rethrow_exception(next.error);
```

Two caveats that must be handled or the idea fails:
- The `tasks`/`local_slices` lists are built from `fs::exists` checks in the serial loop; the prefetch must use the *same* pass-splitting the consumer will use. Simplest: build task lists for chunk k+1 before starting compute on chunk k (the `fs::exists` loop is cheap and stays serial), then prefetch.
- Memory: two layers live at once; halve the `maxBytes` passed to the prefetching layer, or cap `chunk-budget-mib` interpretation accordingly, or peak RSS doubles.

**Gain:** hides essentially all decode time behind compute when both phases are already ≥ core-count; realistically 10–20 % whole-tool. **Output risk:** zero, if the slice→file mapping is unchanged (it is: files are named by `sliceIndex`, order of writing is irrelevant). **Confidence:** gain 70 %, correctness of "identical bytes" 90 % (the only risk is a bug in pass splitting, not semantics).

## 2. Give blosc its own decompression threads

**Where:** `vcr::zarr`'s `read_chunk` path (library code, 27 % bucket). Blosc chunks are internally split into blocks; `blosc_decompress` is single-threaded unless `blosc_set_nthreads()` (or env `BLOSC_NTHREADS`) is set. The current outer `omp for` parallelizes *across chunks*, which is fine — but with blosc multithreading each chunk decode itself uses SSE2 across blocks and, more importantly, zstd inside blosc (`blosc decompressor = zstd`) is a single-threaded stream per chunk. If vc_reader's blosc init leaves nthreads=1, setting:

```cpp
#include <blosc.h>
// once, before opening the array:
blosc_init();
blosc_set_nthreads(std::max(1, omp_get_max_threads() / 2)); // or io_threads
blosc_set_compressor("zstd");
```

lets chunk-level and block-level parallelism combine. Do **not** exceed `ioThreads` overall; measure, because oversubscription can hurt.

**Gain:** if currently nthreads=1 and chunk counts per layer are small (PHerc0211: a 64×64-ish grid of chunks per layer — actually plenty of chunks), the outer loop may already saturate cores and this buys ~0 %. The case it wins: budget-limited passes with few occupied chunks, and YZ layers where chunk count is small. I estimate 0–8 %; the honest statement is "check `blosc_get_nthreads()` first; if it's >1 already, drop this idea." **Output risk:** none (decompression is deterministic). **Confidence:** existence of the win 40 %; risk 5 % (only thread-count tuning).

## 3. SIMD the threshold compare + bit packing in `BinaryChunkLayer::pack`

**Where:** `NormalGridGenerate.new.hpp` `pack()`, the `colStride == 1` branch, lines 296–311. Currently each byte is built with 8 scalar `>=` tests. This runs once per chunk layer over every voxel — it is the CPU part of `read_chunk`, likely 30–50 % of the read bucket ⇒ ~8–13 % of total.

AVX2 version, exact same bit order (bit i = column i):

```cpp
#include <immintrin.h>
for (size_t byte = 0; byte + 32 <= cols; byte += 32) {
    __m256i v = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(in + byte));
    __m256i m = _mm256_cmpgt_epi8(_mm256_sub_epi8(v, _mm256_set1_epi8(threshold - 1)),
                                  _mm256_setzero_si256()); // v >= threshold, careful: see below
    // better: ge = _mm256_min_epu8(v, set1(threshold)) == set1(threshold) for threshold>0
    __m256i one = _mm256_set1_epi8(1);
    // pack bytes: movemask of each byte's LSB after multiply by 1,2,4,...,128
    __m256i weights = _mm256_setr_epi8(1,2,4,8,16,32,64,-128, 1,2,4,8,16,32,64,-128,
                                       1,2,4,8,16,32,64,-128, 1,2,4,8,16,32,64,-128);
    __m256i bits = _mm256_and_si256(m, one);                 // 0/1 per byte
    __m256i prods = _mm256_mullo_epi8(bits, weights);        // powers of two
    // horizontal add within each group of 8 via _mm256_sad_epu8 against zero
    __m256i sums = _mm256_sad_epu8(prods, _mm256_setzero_si256()); // 8 sums per 256-bit lane? no:
    // _mm256_sad_epu8 gives one 64-bit sum per 8-byte group: exactly the packed byte.
    _mm256_storeu_si256(reinterpret_cast<__m256i*>(out + byte/8 /*careful layout*/),
                        sums);
}
```

Cleaner and endian-proof alternative: use `_mm256_movemask_epi8` on the 0/1 bytes per 32 lanes and write 4 bytes per load; fall back to the existing scalar tail (`cols % 32`). Note the exact `>=` semantics: `threshold >= 1` always, so `min(v, t) == t` is a correct branch-free `v >= t` for `t >= 1`.

**Gain:** 5–10 % whole-tool (pack is ~2–4× faster; the YZ `columns` path can be vectorized the same way with a transposing `pack`). **Output risk:** zero — bits are a pure function of voxels; the 2,400-random-volume harness verifies this directly. **Confidence:** gain 75 %, risk 5 % (only SIMD correctness on the tail).

## 4. AVX2 the seed detection (and the vertical passes of the distance map)

**Where:** `vc_reader/src/cpp/thinning/distance.cpp`, the `isSeed[i]` block loop. Commit 3 made it branch-free but still scalar: 12 `max`/compare ops per pixel. With AVX2 processing 32 pixels per iteration:

```cpp
for (int i = 0; i + 32 <= count; i += 32) {
    auto load = [&](int o){ return _mm256_loadu_si256((const __m256i*)(row + start + i + o)); };
    const __m256i side = _mm256_max_epu8(load(-1), load(1));
    const __m256i up   = _mm256_max_epu8(_mm256_max_epu8(above ? load above[-1] ...));
    // above/below need three unaligned loads each relative to x-1
    const __m256i r    = load(0);
    const __m256i mx   = _mm256_max_epu8(side, _mm256_max_epu8(up, down));
    const __m256i seed = _mm256_and_si256(_mm256_cmpgt_epi8(_mm256_sub_epi8(r, _mm256_setzero_si256()), zero) /* r != 0 */,
                                          _mm256_cmpeq_epi8(_mm256_min_epu8(mx, r), r) /* mx <= r */);
    const uint32_t mask = uint32_t(_mm256_movemask_epi8(seed)) & (count - i >= 32 ? 0xFFFFFFFFu : (1u << (count - i)) - 1u);
    while (mask) { const int k = std::countr_zero(mask); mask &= mask - 1;
                   scratch.seedPoints.push_back({start + i + k, y}); }
}
```

`r != 0` must be exact: `r >= 1` ⇔ `r != 0` here since values are 0 or ≥1; `_mm256_cmpeq_epi8(r, zero)` inverted. Identical candidate set ⇒ identical seed order ⇒ identical traces. The vertical phase of `manhattan` (the `stride != 1` branch, `step()` is already described as vectorizable) can take the same treatment, but the horizontal `rowRuns` from commit 3 already skips background fast, so leave it.

**Gain:** seed detection was roughly half of the pre-commit-3 38 % distance+seed bucket; vectorizing gives maybe 3–5× on that portion ⇒ 5–8 % whole-tool (if commit 3 is not applied; with commit 3 applied, less, ~3–6 %). **Output risk:** low but real — the seed *order* feeds trace order; the vector version must push seeds in the same left-to-right, top-to-bottom order (the countr_zero loop does). Mask handling on the tail is the bug magnet. **Confidence:** gain 65 %, risk 15 % (mitigated by the existing random-slice digest test).

## 5. One syscall for the .grid file, and scratch reuse across passes

**Where:** `GridStore::save` + the per-pass `std::vector<ThreadScratch> thread_scratch` and `std::vector<ThreadSliceStats>` (lines 231, 240 of `generate_part.new.cpp`) and `scratch.image` reallocation in `layer.draw` (`image.assign(...)` every slice). File writing sits in the 27 % library bucket. Two cheap fixes:

- Serialize `GridStore` into a `std::vector<char>` and issue one `write()` (or `std::ofstream::write` of the whole span) instead of piecewise segment writes, then `rename` as today. Same bytes, fewer syscalls/fsync pressure.
- Hoist `thread_scratch` and `thread_stats` out of the pass loop (they were hoisted out of the *batch* loop in the old code; commit 1 moved allocation inside). Keep `ThreadScratch` per actual thread, sized `num_threads`, and only *free* the image buffers when `max_part_bytes` shrinks:

```cpp
std::vector<ThreadScratch> scratch(num_threads);      // once per direction
// inside the pass loop, before the parallel for:
const size_t need = max_part_bytes + /* distance + visited headroom */;
for (auto& s : scratch) s.image.reserve(...)           // no shrink; reserve grows only
```

`scratch.image` is `assign`ed each slice anyway (zero + overwrite), so reuse only saves the allocator round-trips and page faults on first passes; the real win is not reconstructing `Traces`/`Scratch` vectors (with their internal buffers) per pass.

**Gain:** 5–8 % whole-tool (mostly the single-write save; the allocation part is 1–3 %). **Output risk:** zero for scratch reuse; the save rewrite must reproduce the byte stream exactly — diff 3,000 random outputs before trusting it. **Confidence:** gain 70 %, risk 10 % concentrated in the save rewrite.

## 6. Fill idle cores by running independent chunk layers concurrently

**Where:** outer loop, lines 100 and 149. `slice_team_threads` is capped by `min(pass_size, budget/max_part_bytes, num_threads)`; on 64 cores with a budget-limited pass of e.g. 16 slices, 48 cores idle. Chunk layers within one direction are fully independent (separate input chunks, separate output files), so replace the serial `for (source_chunk_plan : ...)` with `omp parallel` over chunk plans *with the prefetch idea's pipeline kept serial* — or simpler: convert the inner pass work to `#pragma omp taskloop grainsize(1)` and issue tasks from all chunk plans of the current direction at once, with an atomic counter capping concurrent decodes. The `processed`/metrics accounting must switch to per-thread atomics, and `std::cout` progress logging needs its existing counter discipline kept (it is already atomic-based).

**Gain:** 5–15 % on 64-core machines when passes are budget-limited; near 0 on 16 cores or with generous budgets. **Output risk:** zero in principle (file-per-slice, no cross-slice state); medium in practice — the run-metrics JSON, progress counters and `preview` critical section all become shared-write, and a data race there changes *metrics*, not .grid bytes (ThreadSanitizer should be rerun). **Confidence:** gain 50 %, risk 20 %.

---

## Ranked, best first

1. **Double-buffer layer decode against thinning** — 10–20 % whole-tool, zero output risk, moderate complexity. (Idea 1)
2. **SIMD threshold pack in `BinaryChunkLayer::pack`** — 5–10 %, zero risk, small isolated diff, easy to verify with the existing random-volume test. (Idea 3)
3. **AVX2 seed detection** — 3–8 % (less if commit 3 is in), low risk if the seed order is preserved; the digest test catches mistakes. (Idea 4)
4. **Single-write .grid save + scratch reuse across passes** — 5–8 %, small risk in the save rewrite only. (Idea 5)
5. **Concurrent chunk layers to fill idle cores** — 0–15 %, machine- and budget-dependent; needs the metrics/locking audit and a TSan re-run. (Idea 6)
6. **blosc/zstd decompression threads** — 0–8 %; only worth trying after checking `blosc_get_nthreads()`, and it may be a no-op. (Idea 2)

I would ship 1+3 together first: both are output-neutral by construction, and together they should put the tool clearly above the current speedup on the same byte-identical requirement. I am most sure about 3 (mechanical, testable), least sure about 2 and 6 (both depend on measurements I cannot run here).
