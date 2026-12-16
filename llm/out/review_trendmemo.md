**Verdict:** No successful-path mismatch found for ordinary positive-length inputs, deterministic numerical helpers, and an independent RNG. However, the literal **every-input, including errors** requirement is not satisfied.

References below use `pre` for `llm/facts/stitch/gapfill_pre_memo.c` and `new` for `src/gapfill.c`.

## Concrete findings

1. **Caller-visible `trend` differs on error — breaks bit-identity.**  
   `pre:767,794–795` vs. `new:777,839–840,855`
   
   Trigger: `steps = avail = {1,2,3}`, `ts = {0,1,0}`, `maxOrderIn = 1`, initialize `trend` to `-99`, and have `rng->rand` fail on its first invocation.
   
   Both return `-1` during order-1 condest. The old code has already written the order-1 trend into the caller's buffer; the new code leaves it untouched. The same discrepancy applies to later fit failures and an order-limit error if reached.

2. **Allocation failures are not equivalent — breaks bit-identity.**  
   `pre:759–760,814–818` vs. `new:773,797–798,812–815,850–858`
   
   Trigger: `maxOrderIn = 0` and fault-inject an allocation failure inside the old final `fit_poly` refit. Old returns `-1`; new succeeds because that refit no longer exists. Conversely, retaining per-order trends and matrices can exhaust memory where the old implementation succeeds. Failures before subsequent condest calls can also change RNG consumption.

3. **Zero-length steps change control flow — potential crash in pre-patch / breaks bit-identity.**  
   `pre:780–785` vs. `new:781–786,809,818–821`
   
   Trigger: `nsteps = 0`, `navail >= 2`, successful order-0 fit with nonzero residual and positive `df`. Old evaluates `steps_i[-1]`; new skips the extrapolation test. With a null or ordinary empty-array pointer, the old access is undefined.
   
   Even with a valid preceding element (`int pad[]={4,5}; steps_i=pad+1; avail={1,2,3}`), assuming zero-length numerical helpers succeed and IEEE arithmetic, old extrapolation produces `0/0` MSE and stops before condest; new retains infinite MSE and calls condest.

## Requested category checks

| Category | Result |
|---|---|
| **1. Order-loop exits** | **None found** on successful paths. `new:832–858` matches `pre:768–829`. Both exclude the current order on `df == 0` and excessive condest; include it on MSE stop, max order and CI increase; apply first-minimum AIC over the surviving prefix; and fall back to order zero on NaN. All returned outputs come from the selected order. |
| **2. Cached values and RNG replay** | **None found** under the numerical-helper assumptions below. `new:777–798,839–847,866–869`. Fresh-row `mci` is captured before another fit overwrites `delta`, including condest rollback. Hits replay condest using the retained pivoted `R`. Nearest extrapolation and intersection count are invariant for unchanged inputs. |
| **3. Cross-call reuse** | **None found.** `cw`, `ncw`, `len`, and `steps` change at `new:1034–1049`, before the calls. `ts` changes at `1153–1154`, after clearing at `1143`. Availability changes at `1172`. No intervening code modifies the cached inputs. Also, `1123` and `1136` are mutually exclusive: at most **two** calls occur per cadence, not three. |
| **4. Cache leaks, double frees, bounds** | **None found.** `new:757–765,770–774,797–800,812–813,828–830,872,1143,1180`. Partial rows are counted for cleanup; `R` ownership is transferred; clearing resets the cache. Capacity covers every reachable order below 64, and order 64 is rejected before indexing. Error-output and allocation differences are findings 1–2. |
| **5. Zero/one boundaries** | `nsteps == 0`: finding 3. `navail == 0`: `new:809` explicitly returns `-1`; old delegates to `on_polyfit` (`pre:746,767`), so equivalence cannot be established from these files. `navail == 1`, `nsteps == 1`, and `maxOrder == 0` or `1`: **none found** with normal helper semantics. |

**Verification limitation:** The supplied files omit `octnum` implementations. Successful-path bit-identity still depends on `on_polyconf` producing identical trend bits with non-null versus null `delta`, `S.nc == order + 1`, deterministic refits, and independent ownership of `S.R`. Those are necessary assumptions, not established facts from this patch alone.
