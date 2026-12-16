## 1. Where the 23 seconds goes

**The biggest remaining opportunity is almost certainly the interpreted piecewise robust fitting of the newly filled gaps, not the reflection algorithm itself.** You already have the C implementation of the expensive part; it just isn't being used at those call sites.

Here's my reconstruction of the profile. Times are self times, grouped without intentionally double-counting.

| Work | Self time | Attribution |
|---|---:|---|
| `fill_short_gaps` | 4.11 s | Existing MEX, including its internal C numerics |
| `robustfit`, `wfit`, `madsigma`, `robust_sigma`, anonymous function | 4.36 s | Interpreted robust regression |
| `median` | 2.73 s | Almost entirely robust regression |
| `tcdf`, integer-df helper, `betainc`, `normcdf` | 1.45 s | Mostly regression statistics |
| `qr`, `\`, `sort`, `repmat`, `var` | 1.99 s | Substantial regression contribution, not exclusively |
| Existing event identification and median filter MEXes | 1.14 s | Separate compiled calls |
| `load`, `addpath` | 0.86 s | Input/setup |
| Everything else | ~6.36 s | Arithmetic, harmonic processing, CDPP, indexing, other callers |

The call counts are particularly revealing:

- **29,348 `madsigma` calls = 27,296 weighted fits + 2,052 final scale estimates.** This matches the algorithm in `gapfill.c:165,178` exactly.
- Assuming the shim implements the commented `madsigma` algorithm, those account for **95.5% of all 30,733 median calls**.
- `piecewise_robustfit_timeseries.m:292–293` contributes another two medians per eligible chunk, up to 866. That leaves approximately 519 other medians if all 433 chunks reach that code.
- 2,052 regressions / 433 chunks = **4.74 candidate polynomial orders per chunk**, entirely plausible given the AIC stopping rule at lines 335–363.
- 29,348 expected regression QR decompositions versus 29,550 observed is further corroboration.
- Exactly 2,052 `tcdf` calls strongly suggests one full inferential-statistics calculation per regression. NASA consumes only the coefficients and `stats.s` (lines 338–343).

The likely call chain is:

```text
fill_gaps_in_time_series
  fill_long_quarter_gaps:285       ← probably dominant
  fill_inter_quarter_gaps:384
    piecewise_robustfit_timeseries
      fit_timeseries_chunks (two passes)
        robust_poly_fit_chunk
          robustfit → wfit, madsigma, statistics
```

The reflection function is not itself doing these regressions. Its caller passes `[]` at line 253, bypassing reflection's event-identification and short-gap-fill branches.

**This is inference, not measured caller attribution.** Other callers of piecewise fitting may exist. Inspect `profile("info").Hierarchical` and recursively aggregate the `robustfit` and `median` descendants by ancestor. Also count MEX fallbacks. The flat profile cannot establish the split between lines 285 and 384.

Likewise, the 31 short-gap calls cannot all be explained by the shown stitching code: it makes two per data segment and two per eligible inter-quarter gap, an even total. At least one call originates elsewhere, assuming successful execution.

## 2. Ranked changes

These are engineering estimates for this star, not measured speedups. Savings are incremental unless indicated.

| Rank | Change | Estimated saving/star | Effort |
|---|---|---:|---|
| 1 | Expose `gf_piecewise_robustfit` through MEX | **7–10 s** | Low |
| 2 | Persistent Octave worker; cache invariant setup | **0.2–0.8 s** plus startup | Low |
| 3 | Eliminate redundant median sorting inside C robustfit | **0.1–0.6 s** | Low |
| 4 | Reuse C regression workspaces and design matrices | **0.1–0.5 s** | Medium |
| 5 | Eliminate discarded reflection work | **0.02–0.2 s** | Low–medium |

I would implement #1 and reprofile before committing to #3–5.

### 1. Piecewise MEX — do this first

**Yes, both supplied call sites are suitable for a specialized MEX**, subject to differential testing.

- Both pass five arguments and request one output.
- The input should be a real double column vector; enforce this rather than silently flattening rows. The m-file uses `size(timeSeriesChunk,1)` at line 316.
- Both explicitly pass `false(size(...))`. Supply an actual zero-filled `unsigned char[n]`, not `NULL`: C dereferences it at line 341.
- NASA applies `fix(hours*60/cadenceMinutes)` at lines 277 and 382, then `round` inside piecewise fitting. Pass the already-truncated scalar unchanged. C `round()` agrees for representable values.
- The all-false mask eliminates padding and spline interpolation. Skipping the three empty-query interpolations is numerically appropriate.
- No RNG calls occur within this C routine.

Use a path-shadowing wrapper with a separately named reference m-file. Initially dispatch only supported finite column inputs, valid scalar parameters and all-false masks; otherwise fall back.

Capture every actual invocation from both sites and compare standalone outputs bitwise. Include lengths 1–12, chunk boundaries, odd/even remainders, constant and nearly constant series, and severe outliers.

The saving includes removing unused `tcdf` statistics, interpreted IRLS, and most interpreted medians. **Do not count a separate median MEX or statistics-removal speedup on top of this.**

### 2. Persistent worker

Load packages, establish paths, and load genuinely immutable configuration once. The measured ceiling from `load` and `addpath` is 0.86 s; some loads presumably contain star-specific data.

Verify A–B–A processing against three independent fresh processes. Check per-target stream state, persistent variables, warning settings, and path resolution.

### 3. Sorted median fast path

At C lines 84–86, `work` is already sorted. Inspect `on_median` in `octnum.c`. If it sorts or copies again, implement `on_median_sorted` for the suffix.

Verify against the resolved Octave 8.4 median implementation, particularly even lengths, signed zeros, extreme magnitudes, and NaNs. Do not assume mathematically equivalent midpoint expressions round identically. Saving is zero if the helper already exploits sorted input.

### 4. Reuse regression storage

Lines 120–138 allocate numerous arrays per regression; lines 98–104 allocate again per QR solve. Reuse dimensioned scratch buffers, and cache the polynomial design matrix by `(L,P)` from lines 227–229.

Preserve initialization, leading dimensions, column ordering, `pow` evaluation and BLAS dispatch. Compare every coefficient, `stats.s`, selected polynomial order and resulting trend. Instrument allocation and QR time first; LAPACK may dominate.

### 5. Reflection

Keep the triplicated input initially, but skip processing gaps wholly outside the middle copy (`fill_missing_quarters_via_reflection.m:121–224`). Fills read the original triplicated input, not previously filled output, so discarded outer fills have no downstream dependency.

Preserve complete wraparound gap lengths and taper coordinates. Compute `narrow_sigmoid` once and reverse it for the other weight. Test leading/trailing gaps, multiple reflections, and lengths 19/20. This is unlikely to be a major bottleneck.

## 3. Structural waste and batching

- `fill_gaps_in_time_series:163–165,226` rebuilds a full-star fill mask and performs full-star set operations per segment. Maintain an equivalent mutable mask instead, preserving sorted unique index semantics.
- Lines 206–208 intentionally perform a second short-gap fill with the existing trend to obtain outlier replacement values. This is not redundant detrending.
- Lines 354–361 process both neighboring data segments for each eligible inter-quarter gap. Their masks and boundary conditions differ; blindly reusing a neighboring trend changes results.
- C lines 1001 and 1081 can fit the same end-window trend twice in one cadence. **Do not simply remove the second fit:** `gf_fit_trend` invokes randomized `condest`.
- `perform_quarter_stitching:71,81` repeats attitude correction across harmonic removal, not on identical inputs.

A persistent session fixes setup overhead, not these per-target computations. With only the first CDPP duration, there is no demonstrated cross-duration saving. If expanding durations later, establish exactly which conditioned arrays are duration-independent before sharing them.

## 4. C exactness audit

`octnum.c` and the actual `robustfit.m` shim are absent, so the claimed bit-exactness cannot be independently certified.

| C lines | Finding |
|---|---|
| **343–349** | **Definite bug:** integer division by zero if rounded chunk size is zero and `n>=11`, before the minimum-size clamp. Reject or fall back before division. Validate finite, representable parameters. |
| **226–229, 260–261** | Negative polynomial orders can leave no coefficient allocated before dereferencing `coef[0]`. Reject invalid orders. |
| **220–223** | `on_median(dev,L)` must not reorder `dev`; subsequent screening depends on original cadence alignment. Inspect helper implementation. |
| **90–105, 139–149, 172** | Pivoted QR, rank tolerance, permutation, triangular solve and leverage calculation must match the shim and Octave's LAPACK/BLAS backend. Test near-rank-deficient weighted designs. |
| **165–195** | Verify weighted versus initial rank in MAD calculations, zero-scale handling, convergence limit, variance and reduction order against the shim. Tiny differences can change AIC winners. |
| **253–265** | Zero AIC denominator at maximum permissible order is also present in NASA code. Preserve IEEE behavior. The surprising constant-fit fallback while retaining the selected order is likewise intentional source compatibility. |
| **364** | Potential mismatch: explicit spline extrapolation versus the m-file's `interp1(...,'spline')` without explicit extrapolation. Verify Octave's endpoint behavior. Irrelevant to the two all-false sites, relevant to existing short-gap ports. |
| **369–379** | Disable FP contraction and fast-math; verify Savitzky–Golay coefficients, edge handling and multiplication order independently. |

Finally, gate every optimization on **raw-byte comparisons**, not `isequal`, tolerances or residual norms. Compare dimensions, types, flux, fitted trends, all index vectors, and both `rand` and `randn` states before stream restoration. Any MEX fallback after random draws must restore the entry RNG state before executing the reference.

**My initial target would be 13–16 s/star after the piecewise MEX.** Getting near 3 s requires another substantial redesign or parallel star processing; the existing short-gap MEX alone already exceeds the GPU time.
