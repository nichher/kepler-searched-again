##Correctness review

I checked the packing/draw/budget math for partial chunks (cols not divisible by 8, layers whose extent is not a multiple of the chunk size), border slices, `--sparse-volume`, `--num-parts`, missing/corrupt chunks, threshold 0 and >255, 16-bit input, budget 0, one thread, and the trimming/`sliceCount_` invariants. Those I could not break — notes at the end. Three real defects follow.

---

### 1. `BinaryChunkLayer::occupied()` unions into a default `cv::Rect(0,0,0,0)`, so every part is polluted with the origin corner

**File/line:** `NormalGridGenerate.new.hpp`, `occupied()`, lines 227–236 (`cv::Rect part;` then `part |= block.rect`).

**Trigger:** any slice whose occupied chunk-rects do not already touch row 0 and column 0 — i.e. virtually every real scroll slice whose surface bounding box does not start at the top-left chunk. Concretely, the commit's own test hits it without noticing: volume 16×48×48, chunks 16×16×16, chunk `{0,1,1}` written, XY slice 0. The only occupied rect is (16,16,16,16). `cv::Rect(0,0,0,0) | cv::Rect(16,16,16,16)` is the *bounding box* `Rect(0,0,32,32)`, not `Rect(16,16,16,16)`.

**Effect:** `occupied()` returns `Rect(0,0,32,32)` (+margin → `(0,0,33,33)` after clip) instead of ≈`(15,15,18,18)`. Consequences:

- The image thinned is up to several times larger than needed — commit 2's speedup and memory saving are silently lost whenever the surface is not anchored at the top-left (typical for a scroll slice whose shell sits mid-volume: a true part of e.g. 220×270 becomes ~300×350, ≈1.8× the pixels).
- `max_part_bytes` (generate_part.new.cpp:226–229) is inflated, so `slice_team_threads = min(pass_size, chunk_budget_bytes / max_part_bytes)` drops, sometimes to 1, on slices that should allow full parallelism.

The .grid files are still byte-identical: the enlarged part is a superset of the required part and the extra pixels are all background, so distances, seeds and traces are unchanged (I verified the propagation argument: any L1 path between two in-part points stays inside the rectangular part). So this is a memory/parallelism regression that fires always, not an output bug.

**Certainty:** 92%. `cv::Rect::operator|` is documented as the bounding rectangle; `cv::Rect part;` is `(0,0,0,0)`. The test's `CHECK(part.area() < 48*48)` passes (1089 < 2304) precisely because the bug is present.

**Minimal test** (add to `test_normal_grid_generate.cpp`):

```cpp
TEST_CASE("occupied() excludes the origin when surface is elsewhere") {
    TempDirectory root;
    auto writer = createArray(root.path / "v", {16, 48, 48}, {16, 16, 16});
    std::vector<std::uint8_t> bytes(16 * 16 * 16, 255);
    writer.writeChunk({0, 1, 1}, bytes.data(), bytes.size());
    auto source = vcr::zarr::openArray((root.path / "v").string(), {});
    const BinaryChunkLayer layer(source, NormalGridSliceDirection::XY, 0, {0}, kNoLimit);
    const cv::Rect part = layer.occupied(0);
    CHECK(part.x == 15);          // fails today: returns 0
    CHECK(part.y == 15);
    CHECK(part.width == 18);      // fails today: returns 33
    CHECK(part.height == 18);
}
```

**Fix:**

```diff
--- a/volume-cartographer/core/include/vc/core/util/NormalGridGenerate.hpp
+++ b/volume-cartographer/core/include/vc/core/util/NormalGridGenerate.hpp
@@ -226,11 +226,13 @@
     cv::Rect occupied(size_t slice) const
     {
         cv::Rect part;
+        bool any = false;
         for (const auto& block : blocks_) {
-            if (block.occupied[slice]) part |= block.rect;
+            if (!block.occupied[slice]) continue;
+            part = any ? (part | block.rect) : block.rect;
+            any = true;
         }
-        if (part.empty()) return {};
+        if (!any) return {};
         return cv::Rect(part.x - 1, part.y - 1, part.width + 2, part.height + 2) &
                cv::Rect(0, 0, size_.width, size_.height);
     }
```

---

### 2. `vcr::thinning::trace` with `traces == nullptr`, `outputImage != nullptr` and pruning enabled leaves the output image unwritten

**File/line:** `vc_reader/src/cpp/thinning/trace.cpp`, in `trace()`: the line `auto* visitImage = pruneParams.minLengthPx > 0.0 ? nullptr : outputImage;` (diff line 252), plus the re-rasterise block which is now guarded by `if (traces != nullptr)` and, inside it, `if (pruneParams.minLengthPx > 0.0 && outputImage != nullptr)` (diff lines 338–363).

**Trigger:** `trace(input, h, w, out, /*traces=*/nullptr, scratch, &stats, {minLengthPx = 5})` — any image-only caller with pruning. Old code: `visited` aliased `outputImage`, `std::fill_n(visited.data, n, 0)` ran unconditionally, and `tracePath` wrote visit indices (1..255), so `out` ended as a zeroed visit-index image even with pruning on (old re-rasterise was also inside `if (traces != nullptr)`). New code: `visitImage` is `nullptr` (pruning on), and with `traces == nullptr` the re-rasterise block is skipped entirely — `out` is never initialised, so the caller gets stale/uninitialized memory instead of the old image.

**Effect:** wrong image output for that API combination. `vc_gen_normalgrids` does not hit it (it passes `traces != nullptr`), and the visible tests always pass `&paths`, so in-repo damage is unproven — but the function is a public API and the behavioural change is unconditional.

**Certainty:** 95% that the output differs from the old implementation for this combination; ~40% that a caller exists in the tree (I could not enumerate all binding call sites from the given files).

**Minimal test** (extend `test_native_thinning.cpp`):

```cpp
{
    // image-only caller with pruning: old code produced a zeroed visit-index image.
    const std::size_t h=9,w=17,n=h*w;
    std::vector<std::uint8_t> in(n),out(n,0xAB),ref(n,0xAB);
    for(std::size_t i=0;i<n;++i) in[i]=(i/w+i%w)%7?255:0;
    Scratch s;Stats st;
    trace(in.data(),h,w,out.data(),nullptr,s,&st,{5});
    CHECK(std::any_of(out.begin(),out.end(),[](auto v){return v!=0xAB;})); // fails today: untouched
    CHECK(std::all_of(out.begin(),out.end(),[](auto v){return v<=255;}));
}
```

**Fix:**

```diff
--- a/vc_reader/src/cpp/thinning/trace.cpp
+++ b/vc_reader/src/cpp/thinning/trace.cpp
@@ -252,1 +252,3 @@
-    auto* visitImage = pruneParams.minLengthPx > 0.0 ? nullptr : outputImage;
+    // With no traces to re-rasterise from, an image-only caller must still get
+    // the visit-index image, pruning or not (old contract).
+    auto* visitImage = (pruneParams.minLengthPx > 0.0 && traces != nullptr) ? nullptr : outputImage;
```

With `traces != nullptr` nothing else changes: `visitImage` stays `nullptr` under pruning and the final re-rasterise writes the same pixels as before.

---

### 3. `manhattan.cpp` now refuses to build on big-endian targets

**File/line:** `vc_reader/src/cpp/distance/manhattan.cpp`, line 23 (new): `static_assert(std::endian::native==std::endian::little,"skipBytes assumes little-endian loads");`

**Trigger:** compile for any big-endian target (s390x, big-endian MIPS/POWER). Old code had no endianness assumption and built there.

**Effect:** hard compile failure — a portability regression, not a wrong result. ARM64/x86 (little-endian) are unaffected; `std::countr_zero(word)/8` is correct for little-endian byte order there, which I verified against the run semantics (first differing byte from index `i`, tail handled byte-wise for `extent % 8 != 0`).

**Certainty:** 100% (the static_assert is explicit).

**Fix:** keep the fast path on little-endian, fall back per-byte otherwise:

```diff
--- a/vc_reader/src/cpp/distance/manhattan.cpp
+++ b/vc_reader/src/cpp/distance/manhattan.cpp
@@ -23,7 +23,7 @@
-static_assert(std::endian::native==std::endian::little,"skipBytes assumes little-endian loads");
 // First index from i on whose byte differs from the bytes of skip (all 0 or all 255), or extent.
-inline std::size_t skipBytes(const std::uint8_t* f, std::size_t i, std::size_t extent, std::uint64_t skip) {
+inline std::size_t skipBytes(const std::uint8_t* f, std::size_t i, std::size_t extent, std::uint64_t skip) {
+    if constexpr (std::endian::native==std::endian::little) {
     for(std::uint64_t word;i+8<=extent;i+=8) {
         std::memcpy(&word,f+i,8);
         if(word^=skip) return i+std::size_t(std::countr_zero(word))/8;
     }
+    }
     while(i<extent && f[i]==std::uint8_t(skip)) ++i;
     return i;
 }
```

(Also add `#include <bit>` — already present — and keep `<type_traits>`-free `if constexpr` on `std::endian`, C++20.)

---

### Minor observation (no fix required)

`thinning/distance.cpp` seed-block loop: `std::memcpy(&any, isSeed + i, 8)` reads up to 7 bytes beyond `count` when `count % 8 != 0` (e.g. `cols = 20` → `count = 18`, at `i = 16` reads `isSeed[16..23]`). Those bytes are inside the 256-entry array (max `i+8 == 256`) and hold stale flags from previous blocks, so a spurious non-zero `any` only enters the `k` loop, which is bounded by `std::min(i + 8, count)` and re-tests only valid entries. In-bounds, results unchanged — a small perf wart, not a bug. Zeroing `isSeed[count..]` or masking the last word would remove the stray branch.

### Things I tried to break and could not

- **Partial chunks / sizes not divisible by 8:** `pack` tail loop ORs into zero-initialised bits, YZ `columns` gather bounds `bit < min(8, cols - byte*8)`, padding voxels past the volume extent are read inside the chunk buffer but never emitted. Matches old `distributeChunk` clamping.
- **Multi-pass trimming:** `sliceCount_ >= 1` always (guard `sliceCount_ > 1`), so the pass loop cannot spin forever; all blocks end with `occupied.size() >= sliceCount_` (every reduction re-trims all blocks under the mutex), so `occupied(slice)`/`draw` indexing is safe; block-slice ↔ `local_slices[pass_start+i]` mapping is consistent across different `wanted` values because `sliceCount_` only decreases.
- **Races/deadlock:** one mutex, no nested locks, `pack` outside the lock; preview path is inside `omp critical`; `thread_stats` sized `num_threads` ≥ team size. Consistent with the reported clean TSan.
- **Old vs new preview JPGs:** old `trace(..., nullptr, ...)` passed `nullptr` as `outputImage`, so old previews were also the raw binary slice — identical to `layer.draw(i, whole_slice, preview)`.
- **Budget 0 / one thread / `--sparse-volume` / `--num-parts`:** budget 0 degenerates to one slice per pass (less memory than old, which held a full byte slice); sparse local slice indices are validated against `chunk(sliceAxis)` and volume extent; empty shard ranges produce no work — all as before.
- **`threshold`:** 0 throws in both; >255 truncates via `static_cast<uint8_t>` in both; 16-bit dtype throws in both. Not regressions.
- **Border slices / commit 2 margin:** the 1-pixel ring is provably all background (any foreground lies in an occupied block's rect), every foreground pixel's 8-neighbourhood and distance chains stay inside the rectangular part, and volume-edge clipping reproduces the old border treatment (outside = 255). Commit 3's `rowRuns`, seed block order (row-major preserved: x=0, 1..cols-2, cols-1) and the `stopped` second-walk shortcut are value-equal to the old code on the semantics visible in the diffs.
- **Exceptions in OpenMP regions:** the chunk-read loop captures and rethrows after the region (as before); an exception escaping the slice `parallel for` (e.g. `GridStore::save`) terminates in both old and new — unchanged behaviour.

### Ranked list, best first

1. **`occupied()` origin-corner pollution** — `NormalGridGenerate.new.hpp:227–236`. Fires on essentially all real slices; inflates thinning memory/work and can cut the OMP team to 1, silently undoing commit 2. Files stay identical. 92%.
2. **`trace()` leaves `outputImage` unwritten for `traces==nullptr` + pruning** — `trace.cpp`, `visitImage` line and the `traces != nullptr` rasterise guard. Output-image divergence from old behaviour in a public API; no in-repo caller found. 95% divergence / 40% reachable.
3. **Big-endian build failure** — `manhattan.cpp:23` `static_assert`. 100%, compile-time only.
