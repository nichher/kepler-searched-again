**Verdict: not unconditionally bit-identical.** I found an observable error-path difference. For successful fits with valid, nonempty inputs, deterministic numerical helpers and an ordinary RNG, I found no algorithmic difference.

Below, `pre.c` denotes `llm/facts/stitch/gapfill_pre_memo.c`; `new.c` denotes `src/gapfill.c`.

### Concrete findings

| Severity | Location | Minimal triggering scenario |
|---|---|---|
| **Breaks bit-identity** | `pre.c:767,794–795` vs. `new.c:777,839–840,855` | `steps=avail={1,2,3}`, `ts={1,2,4}`, `maxOrder=1`, initialize `trend` to a sentinel, and have `rng->rand` return an error on its first invocation. Both return `-1`, but the old code leaves the order-1 fit in `trend`; the new code leaves the sentinel untouched. The same discrepancy applies to other errors after a successful intermediate fit. |
| **Breaks bit-identity** (allocation failure) | `pre.c:759–760,815–818` vs. `new.c:773,812–815` | Fail an allocation during the old final refit, with `maxOrder=0` and otherwise successful order-0 fitting. Old returns `-1`; new skips the refit and succeeds. Conversely, retaining multiple rows introduces allocation-failure opportunities absent from the old implementation. Allocation-failure equivalence is not preserved. |
| **Crash** (pre-existing behavior changed) | `pre.c:781` vs. `new.c:818–819` | `navail=2`, `nsteps=0`, `steps_i=NULL`, provided `on_polyconf` accepts zero evaluation points. Old accesses `steps_i[-1]`; new skips that expression. This is an improvement, but not equivalence for that input. The old behavior is undefined. |

### Requested category checks

1. **Order-loop exits — none found** on successful paths (`pre.c:768–829`; `new.c:778–798,832–858`).

   | Exit | Eligible orders for final selection |
   |---|---|
   | `df == 0` | `0..max(order-1,0)` |
   | `mse <= 0` or NaN, applicable branch | `0..order`, current AIC infinite; no condest |
   | `condest > 1e6` | `0..order-1`; `-4` if negative |
   | `maxOrder` reached | `0..order` |
   | CI increase | `0..order` |

   Both use first-minimum AIC and fall back to order zero on NaN trend. Trend, coefficients and `mu` come from the same selected order. The `K == ncom-1` exception correctly still performs condest.

2. **Cached values and RNG replay — none found** (`new.c:774–798,818–822,836–848,866–869`). Fresh `mci` is captured before another append can overwrite `delta`, including on condition-number rollback. Hits replay condest using the retained pivoted `R`. Nearest extrapolation and intersection counting are order-independent for immutable inputs.

   **Verification limitation:** `octnum.c` is not supplied. Exact equivalence still requires `on_polyconf` to produce identical trend bits with and without `delta`, `S.nc == order+1`, deterministic refits, and independent ownership of `S.R`.

3. **Cross-call cache invalidation — none found.** `new.c:1034–1049` constructs `ncw`, `cw`, `len`, and `steps` before any cached call. `cw` is strictly increasing and contained in `steps`, so `ncom == ncw`. No intervening writes to those inputs or `ts` occur. The cache clears at `1143`, before `ts` changes at `1153–1154` or availability changes at `1172`. Moreover, calls at `1123` and `1136` are mutually exclusive: **at most two calls per cadence**, not three.

4. **Cache leaks, double frees, and capacity errors — none found** (`new.c:757–765,770–800,812–815,828–831,872,1143,1180`). Partial rows are counted for cleanup. The capacity covers every reachable order, and order 64 is rejected before indexing. Error-output differences are listed above.

5. **Zero/one boundaries** (`new.c:809–812,818,832–846`):
   - `navail=0`: new explicitly returns `-1`; old behavior depends on the unavailable `on_polyfit` implementation.
   - `nsteps=0`: finding above.
   - `navail=1`, `nsteps=1`, `maxOrder=0` or `1`: **none found** for otherwise valid inputs.

**Bottom line:** The memoization appears sound for ordinary successful executions, subject to the numerical-helper assumptions. The stated requirement covering *every input and error path* is not met.
