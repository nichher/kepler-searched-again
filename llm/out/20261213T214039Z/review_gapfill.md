# Independent review: short-gap filling C port

## Executive assessment

The port is substantially more faithful than a conventional numerical rewrite. In particular, it preserves several counterintuitive details of NASA's implementation that would be easy to “correct” accidentally: the asymmetric lag bounds, the second giant-transit pass using the original fitted trend, the unusual AIC formula for small residuals, and the zero-order fallback in the piecewise fit.

**I would nevertheless not sign off on an unconditional bit-identical-equivalence claim yet.** There are unsupported inputs that the MEX wrappers accept, a discrepancy in spline handling of NaNs, and defects in the comparison harness that allow genuinely different outputs to be reported as identical.

The distinction between the following claims is important:

| Claim | Assessment |
|---|---|
| Faithful implementation of the main DR25 algorithm | Strong |
| Exact equivalence on the ordinary, finite, dense, long-cadence inputs tested so far | Plausible; supported by the reported tests |
| Exact equivalence for every input accepted by the MEX wrappers | False |
| Safe fallback for every unsupported case | False |
| Exact reproduction of MATLAB DR25 rather than the Octave reference | Not established |

This is a **static review of the supplied listings**. I have not executed the code, inspected the installed Octave sources, or independently reproduced the reported whole-star comparisons. In particular, `octnum_tinv.inc`, the compiler flags, `find_datagap_locations.m`, and `identify_contiguous_integer_values.m` were not supplied. I distinguish findings established from the listings from differential tests needed to settle remaining questions.

Throughout, `P` denotes the DR25 parameter structure given in the question.

---

# 1. Confirmed findings

## 1. High — The comparison harness can certify different outputs as identical

**Files:**

- `src/mex/fill_short_gaps.c:119–135, 175–190`
- `src/mex/identify_astrophysical_events.c:50–59, 80–84`

Both comparison functions check the number of elements, but not the array dimensions.

The first additionally converts logical values to double before comparison. Neither comparator checks complex components, and both deliberately consider any two NaNs equivalent.

Consequently:

| Reference | C result | Current comparison |
|---|---|---|
| `zeros(0,0)` | `zeros(0,1)` | Identical |
| `[1 2 3]` | `[1;2;3]` | Identical |
| `logical([0;1])` | `[0;1]` | Identical |
| `1+2i` | `1` | Imaginary difference not checked |
| Octave `NA` | Ordinary `NaN` | Identical |

The first of these is an actual discrepancy in this port, described in finding 2.

This matters beyond cosmetic shape differences. A row instead of a column can cause implicit expansion in a subsequent operation and change an \(n\)-element calculation into an \(n\times n\) calculation.

**Smallest fix:** Before comparing elements, compare:

1. `mxGetClassID`.
2. Number of dimensions.
3. Each dimension.
4. Real versus complex.
5. Sparse versus full storage.

For a literal bitwise claim, compare the underlying representations, including NaN representations. If treating all NaNs as equivalent is intentional, retain that as a separate, explicitly named relaxed comparison.

**Impact:** This directly weakens the evidence supporting all existing check-mode equivalence claims. It does not mean the numerical comparisons already performed are wrong, but they establish less than advertised.

---

## 2. Medium — No-gap automatic event detection returns the wrong empty-array shape

**Files:**

- `src/mex/fill_short_gaps.c:21–24, 83–91`
- `src/gapfill.c:899–917`
- `tps/search/mfiles/fill_short_gaps.m:159–178`
- `dv/validate/mfiles/cotrending/identify_astrophysical_events.m:90–94`
- `pdc/mfiles/shortgapfill/identify_giant_transits.m:153–159`

**Concrete input:**

```matlab
x = [1;2;3];
g = false(3,1);

[y,a] = fill_short_gaps(x,g,0,false,P);
```

The reference follows this path:

1. Automatic event detection is requested.
2. Only three samples are available.
3. `identify_giant_transits` returns `fittedTrend = []`.
4. `identify_astrophysical_events` returns `indexOfAstroEvents = []`.
5. `fill_short_gaps` takes its no-gap early return.

The reference therefore returns an event array of size `0×0`.

The MEX wrapper calls `col_from(t,0)`, which constructs a `0×1` array.

The discrepancy is hidden by finding 1.

The distinction is important here because the ordinary, non-early-return path **does** explicitly execute `indexOfAstroEvents(:)` at reference line 511. It is not correct simply to change every empty event output to `0×0`.

**Smallest fix:** Special-case the early automatic-identification result when it is empty, preserving the shape returned by the identification function. Leave the final `(:)` behavior of the non-early path intact.

Add a regression test using `size`, not just `numel` or an elementwise comparison.

---

## 3. High — Unflagged NaNs are not handled like Octave's spline implementation

**Files:**

- `src/octnum.c:480–545`
- `src/gapfill.c:358–366, 919–924`
- `common/mfiles/stat_dsp/piecewise_robustfit_timeseries.m:127–135`
- `tests/octave/gate3b/shims/interp1.m:13–21`

Octave's `spline.m` has special handling for NaNs in the ordinate data: it interpolates missing ordinate values using the non-NaN samples before constructing the final spline.

The C implementation immediately constructs the spline equations using every supplied `y[i]`. There is no corresponding NaN-repair step.

This is not completely protected by the NaN handling in `gf_identify_giant_transits`, because that function modifies its private copy of the gap mask. `gf_fill_short_gaps` can subsequently call `gf_piecewise_robustfit` with the original series and original mask.

It also occurs when event detection is bypassed entirely.

**Concrete differential test:**

```matlab
x = ones(200,1);
x(1) = NaN;

g = false(200,1);
g(75:200) = true;
x(g) = 0;

[y,a,lg,u,tr] = fill_short_gaps(x,g,[],false,P);
```

The gap has length 126, so the DR25 AR filler skips it. This isolates the trend calculation from random draws and AR prediction.

The unflagged NaN is among the spline input ordinates. In C it enters the tridiagonal right-hand side and can contaminate extrapolation at the other end of the series.

An even cleaner primitive-level test is:

```matlab
x  = (1:8)';
y  = [NaN;1;1;1;1;1;1;1];
xi = [9;10];

interp1(x,y,xi,'spline','extrap')
```

Compare that with `on_interp1_spline_extrap`.

**Smallest fix:** Until the special NaN path is ported, return an unsupported-case status from the spline primitive if any input ordinate is NaN. Propagate that status to the existing M-file fallback.

Do not silently change the original gap mask globally: that is not what NASA's code does either.

**DR25 relevance:** This is one of the more important numerical findings because it does not require changing any DR25 parameters. Whether it occurs in production depends on the strength of the upstream data-quality invariant.

---

## 4. High — MEX input validation does not establish the storage assumptions used by the C port

**Files:**

- `src/mex/fill_short_gaps.c:27–31, 37–79, 101–107`
- `src/mex/identify_astrophysical_events.c:21–38`
- `src/mex/gf_common.h:50–68`

The conversion code assumes dense real arrays with the appropriate element representation, but the predicates do not consistently establish those properties.

In particular:

- Neither wrapper excludes sparse arrays consistently.
- `identify_astrophysical_events.c:35` treats every nonlogical gap mask as a double array.
- The latter wrapper does not reject complex gap masks.
- The field extractor accepts nonscalar parameter fields by taking their first element.

For example, an otherwise ordinary light curve accompanied by a gap mask stored as `uint8`, or a dense light curve accompanied by a sparse logical mask, is not covered by the stated dense-double/logical conversion implementation.

The C path should not be entered for those representations.

**Smallest fix:** Centralize the accepted input predicates. Require full, real double vectors for numerical vector inputs and full logical vectors for the ordinary gap-mask contract. If supporting double gap masks intentionally, validate their numeric and indexing semantics separately.

Require parameter fields to be real, scalar and finite where the algorithm requires finite values.

Decline unsupported representations before extracting their numerical data.

This is a prerequisite for the wrapper's claim that unsupported calls safely reach the original M-file.

---

## 5. High — The wrappers accept incompatible vector orientations

**Files:**

- `src/mex/identify_astrophysical_events.c:21–38`
- `src/mex/fill_short_gaps.c:27–31, 71–79`
- `dv/validate/mfiles/cotrending/identify_astrophysical_events.m:103–112`
- `pdc/mfiles/shortgapfill/identify_giant_transits.m:148–151, 341–343`
- `tps/search/mfiles/fill_short_gaps.m:208, 331–345`

The identification wrapper explicitly accepts row-vector flux. The top-level M-file, however, does not normalize `targetFlux` before subtracting the returned fitted trend.

`identify_giant_transits` converts its own input to a column. Thus the returned trend is a column even when the original target flux is a row.

**Concrete input:**

```matlab
[a,tr] = identify_astrophysical_events( ...
    ones(1,8),false(1,8),P);
```

At reference line 103:

```matlab
targetFlux = targetFlux - fittedTrend;
```

Octave applies implicit expansion between a `1×8` row and an `8×1` column, producing an `8×8` array. The C port instead performs eight scalar subtractions. The subsequent microlensing pass is therefore not equivalent; the reference can also fail due to incompatible dimensions.

There is a corresponding issue with a supplied row-vector `fittedTrend` in `fill_short_gaps`:

```matlab
x = (1:20)';
g = false(20,1);
g(10) = true;

fill_short_gaps(x,g,[],false,P,[],zeros(1,20))
```

The C wrapper flattens the trend. Octave does not flatten it before subtracting it from the flux.

**Smallest fix:** Restrict the fast path to the column-vector orientations that have actually been validated. In particular:

- Require column flux in the identification wrapper.
- Require column fitted trend when supplied.
- Require compatible gap-mask dimensions rather than merely equal element counts.

For exact reproduction, do not normalize the reference's inputs on its behalf; fall back instead.

---

## 6. Medium — Numeric 0/1 gap masks are not equivalent to logical gap masks

**Files:**

- `src/mex/fill_short_gaps.c:27–31, 53–55`
- `src/mex/identify_astrophysical_events.c:33–36`
- `common/mfiles/stat_dsp/piecewise_robustfit_timeseries.m:127–135`

The C wrappers interpret any nonzero gap indicator as true.

That is suitable for reproducing operations such as `find(g)` or `~g`, but not for all uses of the original array.

The reference also uses:

```matlab
timeSeries(gapIndicators) = ...
```

This requires a logical mask for logical indexing. A double array containing zeroes is instead treated as an array of numeric subscripts, with zero being an invalid index.

**Concrete input:**

```matlab
x = (1:30)';
g = zeros(30,1);       % double, not logical
g(15) = 1;

fill_short_gaps(x,g,[],false,P)
```

The ordinary piecewise-fit path reaches the indexed assignment at line 133. The M-file does not have the same semantics as the normalized C mask.

**Smallest fix:** Require a logical mask on the fast path whenever the original mask is passed through to the piecewise fitting code. The simplest conservative implementation is to require logical masks throughout.

This is consistent with NASA's documented input contract.

---

## 7. High — Parameter values can enter C operations outside their valid numerical domain

**Files:**

- `src/mex/gf_common.h:50–68`
- `src/gapfill.c:226–229, 243–261, 343–351, 466–468, 505–507, 884–886, 985–992`

The wrapper checks field presence, but does not validate the domain of the parameters derived from those fields.

One particularly clear case is the chunk length:

```c
int chunk = (int)round(chunkIn);
...
int numChunks = n / chunk;
if (chunk < 5) chunk = 5;
```

The division occurs **before** the minimum chunk-size adjustment.

A configuration with a zero derived chunk length and a series of at least 11 samples therefore reaches an invalid integer division.

For example, a chunk length specified in hours that converts to less than one cadence has this problem.

The same absence of domain checks affects:

- Negative polynomial orders.
- Invalid or nonfinite cadence durations.
- Negative maximum transit durations.
- Out-of-range floating-point-to-integer conversions.

These are not ordinary DR25 configurations, but the wrappers currently accept them.

**Smallest fix:** Validate the parameter structure and its derived quantities before entering the C implementation. For the currently supported algorithm, require at least:

- Positive finite cadence duration.
- Positive integral derived chunk length.
- Nonnegative integral polynomial order within the supported limit.
- Positive integral AR-order limit within the supported limit.
- Nonnegative finite derived maximum transit duration.
- Finite, representable correlation-window limits.

Decline configurations outside the validated domain. Do not merely clamp them to potentially different scientific settings.

---

## 8. Medium — Short-cadence giant transits are processed using long-cadence rules

**Files:**

- `src/gapfill.c:400–403, 432–440, 466–468`
- `pdc/mfiles/shortgapfill/identify_giant_transits.m:317–327, 418–432`

The C implementation explicitly hardcodes the long-cadence behavior:

```c
if (nvalid > 1) {
    a -= 2;
    b += 2;
    ...
}
```

The reference selects different rules:

| Cadence duration | Minimum valid samples to pad | Padding |
|---|---:|---:|
| Greater than 5 minutes | 2 | 2 |
| At most 5 minutes | 6 | 25 |

**Concrete scenario:** Set the cadence duration to one minute. A detected run of three consecutive valid outliers is padded by two cadences on either side in C, but is not padded at all in the M-file.

A run of six outliers is padded by 25 cadences in the M-file, versus two in C.

This changes event masks, duty cycles, and potentially subsequent AR windows and random-number consumption.

**Smallest fix:** If the project supports only long cadence, decline calls with `cadenceDurationInMinutes <= 5`.

Otherwise pass the cadence duration into `isolate_giant_transits` and implement the two constants and thresholds shown above.

**DR25 relevance:** None for the stated 29.4244-minute configuration. This is a definite unsupported-case fallback defect, not a defect in the reviewed long-cadence rule.

---

## 9. Medium — Fractional correlation-window lengths change colon/intersection semantics and RNG consumption

**Files:**

- `src/gapfill.c:979–993`
- `tps/search/mfiles/fill_short_gaps.m:297–323`

The reference constructs an actual colon range:

```matlab
(i-iAttempt*correlationWindowLength): ...
    (gapIndices(end)+iAttempt*correlationWindowLength)
```

It then intersects this range with integer cadence indices.

C instead converts the endpoints to integers and iterates over the integers between them.

These are not equivalent if the correlation-window length is fractional.

**Concrete input:**

```matlab
Q = P;
Q.maxCorrelationWindowXFactor = 5.004;
% maxCorrelationWindowLimit is approximately 125.1

x = (1:6)';
g = false(6,1);
g(3) = true;

[y,a,lg] = fill_short_gaps(x,g,[],false,Q,[],zeros(6,1));
```

The adaptive window is too short to override the configured limit.

For the five attempts the reference constructs ranges with fractional starting points. None of their elements are integer cadence indices. The intersections remain empty, so the gap is left unfilled and no gap-noise sample is drawn.

C truncates the endpoints, finds the available cadences on its first attempt, and proceeds to the fill.

**Smallest fix:** Require the derived correlation-window limit to be integral on the C fast path. All the other window-length choices are integral for the ordinary DR25 configuration.

This is a particularly useful regression test because it checks both the resulting gap indicator and the RNG state.

---

## 10. Medium — An explicitly empty maximum duty cycle is not implemented

**Files:**

- `src/mex/identify_astrophysical_events.c:25–29`
- `src/gapfill.c:465, 487–523`
- `pdc/mfiles/shortgapfill/identify_giant_transits.m:120–128`

The reference distinguishes:

- Missing `maxDutyCycle`: default `0.2`.
- Empty `maxDutyCycle`: disable the duty-cycle restriction by setting it to `1`.
- Negative `maxDutyCycle`: likewise set it to `1`.

The wrapper does:

```c
if (nrhs >= 5) maxDuty = mxGetScalar(prhs[4]);
```

It does not recognize the empty-array case.

**Concrete input:**

```matlab
[a,tr] = identify_astrophysical_events(x,g,P,false,[]);
```

For a series containing giant transits, interpreting an empty argument as zero rather than one changes the number of duty-cycle iterations. Extracting a scalar from an empty value is not an implementation of the documented empty-argument behavior.

**Smallest fix:**

```c
if (nrhs >= 5)
    maxDuty = mxIsEmpty(prhs[4]) ? 1.0 : mxGetScalar(prhs[4]);
```

Also decline nonscalar or nonfinite nonempty values.

A related unsupported case is a configuration for which the initial `while` at reference line 201 is never entered. The reference can leave required outputs undefined, whereas the C function returns initialized empty vectors. Validate that case separately rather than manufacturing a successful result.

---

## 11. Medium — The real-only implementation does not preserve negative-FPE behavior

**Files:**

- `src/octnum.c:689–703`
- `src/gapfill.c:1020–1023, 1092–1097`
- `pdc/mfiles/shortgapfill/autoregressburg_modified.m:61–74`
- `tps/search/mfiles/fill_short_gaps.m:461–465`

In exact arithmetic, Burg's reflection coefficients should have magnitude at most one. In floating-point arithmetic the numerator and denominator are evaluated using different expressions and different BLAS operations.

There is no guarantee that:

```c
1 - km * km
```

is nonnegative for all representable inputs.

When the minimum FPE is negative:

- Octave's `sqrt` produces a complex result.
- C's real `sqrt` produces a NaN.

The C wrapper has no complex-output path.

A useful concrete numerical test targets the subnormal range:

```matlab
a = 1.125 * 2^(-537);
x = [2*a;0;2*a;0];

[order,FPE,k,e] = choose_fpe_model_order(x,2);
```

After centering, the samples alternate between `a` and `-a`. With ordinary gradual underflow, the squared samples and twice the cross-products round differently in subnormal arithmetic. This can produce a reflection coefficient with magnitude greater than one.

The top-level test is:

```matlab
g = logical([0;1;0;0]);
y = fill_short_gaps(x,g,[],false,P,[],zeros(4,1));
```

The precise BLAS behavior on the target machine should be recorded, particularly whether flush-to-zero is enabled.

**Smallest fix:** When prediction error is enabled, decline the C path if the selected variance is negative, before applying the real square root. Let the existing RNG rollback and M-file fallback handle the reference behavior.

Do **not** silently replace a negative FPE with zero if reference equivalence is the objective.

**DR25 relevance:** Probably extremely low for ordinary flux magnitudes. The semantic discrepancy is real; the example is deliberately an extreme numerical stress test.

---

## 12. Medium — RNG rollback does not preserve Octave's legacy generator mode

**Files:**

- `src/mex/gf_common.h:36–48`
- `src/mex/fill_short_gaps.c:151–169`

The wrapper saves and restores the Octave generators through:

```matlab
rand("state")
randn("state")
```

and their setters.

Octave supports both the modern `"state"` generator interface and the legacy `"seed"` generator interface. Setting `"state"` selects the modern generator. Saving the modern state is not sufficient to restore the semantics of a caller that selected the legacy generator.

**Concrete test:**

```matlab
rand("seed",123);
randn("seed",456);

% Run a no-gap case in check mode, or force a C decline.
% Compare the next values against a pure-M run from the same seeds.
r = [rand(),randn()];
```

A no-gap case is useful because the scientific code should consume neither stream.

**Smallest fix:** Establish and enforce a modern-generator-only contract for the accelerated pipeline, including check mode, or implement preservation of the active generator family in addition to its state.

The state getter and setter helpers should also check the return status from `mexCallMATLAB`; otherwise the wrapper cannot guarantee rollback if a callback fails.

**Verified correct:** For the normal modern Octave generators, the overall strategy of saving both streams, restoring both after a decline, and restoring both before executing the reference in check mode is correct.

---

## 13. Medium — Allocation failure can silently change numerical results

**Files:**

- `src/octnum.c:93–99, 110–118, 178–181, 469–476`
- `src/gapfill.c:220–225, 415–422, 770–775, 1101–1103`
- `src/mex/fill_short_gaps.c:87–90`
- `src/octnum.c:655–667`

Most allocation failures are correctly returned through `TRY` or an explicit return code. Several important exceptions remain.

| Function | Failure behavior |
|---|---|
| `on_median` | Returns `NAN`, indistinguishable from a data NaN |
| `on_mad1` | Returns `NAN` |
| `probe_type` | Returns `MT_FULL`, potentially changing solver dispatch |
| `on_interp1_nearest_extrap` | Returns without producing the requested interpolation |
| MEX event-output conversion | Temporary allocation is not checked |
| FFTW plan creation | Plan creation is not checked before execution |

For example, if the median allocation fails at `gapfill.c:220`, all the comparisons at line 223 can become false. The function then returns the original chunk as though it legitimately had fewer than two candidate samples. The top-level call can still report success.

This is particularly undesirable in a large batch run under memory pressure, where the project wants a reliable distinction between a scientific result and a failed computation.

**Smallest fix:** Return an explicit failure status from the allocation-dependent numerical helpers, with the numerical result in an output parameter. Propagate failures to the M-file fallback. Check output-conversion allocations and FFTW plan creation as well.

For the median and MAD helpers, reusable caller-provided scratch space would also remove many allocations from the inner loops.

---

## 14. Low — A partial event vector can be leaked on an error return

**File:** `src/gapfill.c:899–905, 1122–1128`

`ae` is a block-local vector:

```c
gf_ivec ae = {0};
...
TRY(gf_identify_astrophysical_events(..., &ae, ...));
...
gf_iv_free(&ae);
```

If event construction fails after allocating part of the returned vector, `TRY` jumps to the outer cleanup label, bypassing `gf_iv_free(&ae)`.

This is an error-path ownership defect, not a normal successful-call leak.

**Smallest fix:** Move `ae` into the function's ordinary cleanup scope and free it at `done:`.

---

## 15. Medium — Array-length and FFT-size arithmetic have no enforced upper domain

**Files:**

- `src/mex/fill_short_gaps.c:38–40, 58`
- `src/mex/identify_astrophysical_events.c:22–24`
- `src/gapfill.c:19–25`
- `src/octnum.c:643–649`

Octave array dimensions use a wider size type than the C port's `int` on typical 64-bit installations. The wrappers narrow dimensions before establishing that they are representable.

The FFT length additionally has to accommodate the next power of two at least as large as `2*n-1`:

```c
int M = 1;
while (M < 2 * n - 1) M <<= 1;
```

Not all positive `int` values of `n` have a representable FFT length under this scheme.

The vector growth operation likewise assumes that its next doubled capacity remains representable.

**Concrete scenario:** Reusing these numerical primitives for a very long combined time series, rather than a single Kepler star, can exceed the supported integer range even on a machine with ample memory.

**Smallest fix:** Check dimensions before narrowing them, use checked size arithmetic, and explicitly decline lengths whose required transform size is not representable by the selected FFTW interface.

A well-defined project-specific upper bound on series length is entirely reasonable here.

**DR25 relevance:** Ordinary Kepler light curves are far below these limits.

---

# 2. Numerical faithfulness: what is verified correct

These are source-level checks, not claims that I reproduced the final floating-point bits on the target machine.

## 2.1 Gap enumeration, ordering and availability

**Verified correct — `src/gapfill.c:907–960, 1115–1121` against `fill_short_gaps.m:164–178, 224–264, 490–511`.**

- No-gap early return.
- Computing an otherwise missing trend only when the fifth output is requested.
- Removing supplied event indices that overlap gaps on the non-early path.
- Grouping adjacent gap cadences into maximal consecutive runs.
- Reversing the first run when it begins at cadence 1.
- Marking extrapolation cadences at both ends.
- Skipping gaps strictly larger than the configured limit.

That last point is worth emphasizing: the NASA comment says `>=`, but the executable code uses `>`. The C version correctly follows the executable code. A gap of exactly 125 samples remains eligible under DR25.

The mask-based implementation of `union` and `setdiff` also correctly preserves sorted unique cadence indices on the ordinary non-early path.

---

## 2.2 AR correlation windows and lag bounds

**Verified correct — `src/gapfill.c:962–1050` against `fill_short_gaps.m:270–392, 618–635`, for integral window parameters.**

The C expressions for the spans are correct:

\[
\operatorname{spanLeft}
 = \min(\max(i-\mathrm{lo},0),\mathrm{len}),
\]

\[
\operatorname{spanRight}
 = \min(\max(\mathrm{hi}-i,0),\mathrm{len}).
\]

The apparently asymmetric strict inequalities in the one-sided cases match NASA's code:

- No left span: `lag < spanRight`.
- No right span: `lag > -spanLeft`.

The internal-window cases correctly use inclusive bounds.

The implementation also correctly:

- Recomputes a window when the transit-association status changes.
- Recomputes when no old lags remain usable.
- Retries up to five times for at least three correlation-window samples.
- Uses the nearest available sample on each side as the AR-window anchor.
- Removes unavailable samples within the selected AR window.
- Reuses the previously computed AR model until the reference calls for a replacement.

### Bounds of the correlation lookups

**Verified correct for ordinary supported inputs.**

The retained lags satisfy:

\[
|\ell_a| \leq \mathrm{len}-1.
\]

Furthermore,

\[
|\ell_a-\ell_b|
= |c_a-c_b|
\leq \mathrm{hi}-\mathrm{lo}
= \mathrm{len}-1.
\]

Thus `r[abs(lags[a])]` and `r[abs(lags[a]-lags[b])]` at lines 1059–1060 are within the computed correlation vector.

There is no missing one-based offset here. The zero-lag correlation is already stored at C element zero.

---

## 2.3 Giant-transit association during gap filling

**Verified correct — `src/gapfill.c:841–876, 1098–1114` against `fill_short_gaps.m:468–486, 540–608`.**

The C code correctly mirrors:

- The left neighbor being exactly `i-1`, rather than the nearest available sample to the left.
- The right neighbor being the first available sample strictly greater than `i`.
- The differing rank-distance cutoffs for left and right transit association.
- Descending flux sorting.
- The first matching rank when values tie.
- The exclusion of zero samples from the correlation-window MAD.
- Temporarily removing the first contiguous event run bordering the right edge of the gap.
- Adding the removed event indices back at the end.

Those asymmetries are in the reference and should not be simplified.

---

## 2.4 Giant-transit detection itself

**Verified correct for long cadence and ordinary duty-cycle arguments — `src/gapfill.c:401–529` against `identify_giant_transits.m:106–289, 336–440`.**

In particular:

- NaNs are converted into gaps in the local detection copy.
- Fewer than four available samples produce no trend.
- End gaps are initially filled with the median available flux.
- The residual median excludes gaps.
- The right-tail center excludes gaps.
- The subsequent median absolute deviation includes the entire right tail, including any gap samples that entered it.

That last behavior is unusual, but the C implementation accurately follows reference lines 348–359.

Also verified:

- The second pass operates on compacted normal indices.
- Its results are mapped back through the original normal indices.
- The second-pass threshold scaling is clipped to `[0.5,1]`.
- Padding is clipped at the series boundaries.
- The maximum transit length is imposed before intersecting with valid indices.
- Duty cycle is divided by the full time-series length, not the number of available samples.
- The already-computed trend is retained across duty-cycle iterations.

The latter is particularly important. Reducing the nominal chunk length does not necessarily imply that NASA recomputes the trend, because it supplies the previous trend to the next call.

The C implementation correctly retains it.

---

## 2.5 Piecewise robust fitting

**Verified correct — `src/gapfill.c:206–383` against `piecewise_robustfit_timeseries.m:81–166, 176–265, 273–375`, apart from the previously noted unsupported cases.**

I checked:

- Fewer than two available samples.
- The special path for fewer than 11 cadences.
- Chunk-size rounding.
- Remainder distribution.
- Half-chunk offset.
- Left and right padding based on the number of original gap cadences.
- Clipping padding to the available samples on each side.
- Removing padding before concatenating the fits.
- Inclusion of gap values in the outlier-screening absolute-deviation median.
- Exclusion of gap indices from the actual fit.
- Polynomial-order restriction to `nf-2`.
- The variance threshold of `1e-9`.
- AIC evaluation and strict improvement.
- The two-orders-past-best stopping rule.
- The fallback to the constant coefficient if no fit is explicitly constructed.
- Independent replacement of NaN taper weights with `0.5`.
- Savitzky–Golay window and order selection.

One subtle point that is correctly retained: when the maximum attempted polynomial order is reached without satisfying the two-orders-past-best stopping rule, NASA returns the constant fit without necessarily resetting `fittedPolyOrder`. The C implementation preserves that order for the subsequent smoothing-order calculation.

---

## 2.6 Robustfit numerical structure

**Verified correct against the supplied stand-in — `src/gapfill.c:79–200` against `tests/octave/shims/robustfit.m:20–118`.**

The following match:

- NaN-row filtering.
- Explicit constant column.
- Rejection of `n <= p`.
- Pivoted economy QR.
- Rank tolerance `abs(R(1))*max(n,p)*eps`.
- Scattering the estimated coefficients through the permutation.
- Zero coefficients on nonestimable columns.
- Leverage calculation using the estimable columns divided by the leading triangular block.
- Leverage cap at `0.9999`.
- Adjusted residuals.
- OLS scale using `n-xrank` degrees of freedom.
- Iteration convergence test with relative tolerance `sqrt(eps)`.
- Maximum of 50 iterations.
- MAD scale excluding the first `rank-1` absolute residuals.
- Bisquare tune `4.685`.
- Weighted QR with rank recomputation.
- The final robust-scale correction and combination with the OLS scale.

The final `stats.s` expression has the correct weighting and parenthesization.

I found no incorrect permutation direction in either the initial or weighted regression solve.

This establishes agreement with **the supplied shim's algorithm**, not with the proprietary MATLAB implementation.

---

## 2.7 `fit_trend`, AIC and polynomial scaling

**Verified correct — `src/gapfill.c:732–823` against `pdc/mfiles/shortgapfill/fit_trend.m:44–193`.**

The implementation correctly retains:

- Maximum order `min(configuredOrder, navail-1)`.
- The initial confidence-interval limit of `1e9`.
- The `df == 0` rollback.
- The intersection-based sample count.
- The separate extrapolation-error calculation.
- Both unusual AIC branches.
- `Inf` when `K == n-1`.
- The strict conditioning cutoff `condest(R) > 1e6`.
- The strict confidence-interval comparison.
- Truncation of the AIC array to the final attempted order.
- Recomputing the selected polynomial.
- The final zero-order recovery on a NaN trend.

The polynomial code also correctly distinguishes the centered/scaled three-output `polyfit` path from the unscaled constant-fit path.

**Minor implementation difference, not an ordinary output bug:** `fit_poly` computes the confidence interval before the caller tests `S.df == 0`, whereas NASA tests `df` immediately after `polyfit`. Avoiding this unnecessary calculation would be cleaner, particularly for ill-conditioned interpolation fits.

---

## 2.8 BLAS/LAPACK dimensions and coefficient permutations

**Verified correct as to argument dimensions and storage layout — `src/octnum.c:153–174, 239–343, 353–389`.**

I checked:

- `dgemv('T')` and `dgemv('N')` dimensions and leading dimensions.
- The single-column and single-row dot-product paths.
- The `dsyrk('U','T')` single-result self-product setup.
- Economy QR storage and extraction of the upper triangle.
- Conversion of LAPACK's one-based pivot indices to zero-based indices.
- Coefficient scattering through `qr.perm`.
- Transposition of the right-hand side for matrix right division.
- The transposed triangular solve.
- Cholesky followed by LU recovery when Cholesky fails.
- The exact-singularity least-squares recovery structure.

For ordinary finite, nonsingular matrices, I found no dimension or transpose error.

The distinction between the pivoted `S.R` used by `condest` and the independently unpivoted `R0` used by the `polyconf` shim is correctly preserved.

The Fortran declarations assume an LP64 BLAS/LAPACK interface and the stated gfortran hidden-string-length ABI. That assumption needs to remain a build requirement, especially on rented machines with alternative vendor libraries.

---

## 2.9 `polyconf`

**Verified correct against the supplied shim — `src/octnum.c:411–442` against `tests/octave/gate3b/shims/polyconf.m:15–45`, subject to the `tinv` values themselves.**

The C implementation correctly constructs:

1. Centered/scaled query coordinates.
2. The descending-power Vandermonde matrix.
3. An unpivoted QR of `S.X`.
4. `E = A / R0`.
5. Rowwise leverage magnitudes.
6. The observation-prediction correction.
7. The Student critical value multiplied by `normr/sqrt(df)`.

In particular, the implementation retains the shim's explicit intermediate square root and subsequent square:

```matlab
e = sqrt(sum(E .* E, 2));
e = sqrt(1 + e.^2);
```

Replacing this with the algebraically simpler `sqrt(1+sum(...))` would not necessarily preserve bits.

---

## 2.10 Burg AR, FPE and prediction noise

**Verified correct for ordinary finite, real results — `src/octnum.c:675–706`, `src/gapfill.c:1012–1023, 1051–1097` against `autoregressburg_modified.m:40–85`, `choose_fpe_model_order.m:75–104`, and `fill_short_gaps.m:398–465`.**

The implementation preserves:

- Mean subtraction before Burg estimation.
- Initial error `x'*x/N`.
- Forward and backward residual slices.
- Updating both residual vectors using the old values.
- The coefficient reversal.
- The error recurrence.
- Dropping the zero-order error before FPE selection.
- The factor `(N+k)/(N-k)`.
- First-minimum model selection.
- The fallback to uncertainty squared when the AR solve has NaNs.
- The use of the original detrended sample in that fallback.
- RMS uncertainty propagation based on the retained lags.
- Clipping one Gaussian draw to `[-3,3]`.
- Adding the noise after adding the trend.

The fixed arrays are sufficient for ordinary DR25: model order is at most 25, and the ordinary two-sided AR selection contains at most 50 samples.

The larger AR orders nominally accepted by line 1018 are not equally well justified against the fixed-size fallback workspace. I would constrain the accepted configuration to the proven capacity unless that broader configuration is explicitly tested.

---

# 3. Numerical questions requiring targeted tests

These are **not counted as confirmed defects**. The supplied listings are insufficient to settle them conclusively, and the existing whole-star tests do not necessarily exercise the relevant branch.

## 3.1 `condest` / `normest1`: random redraws and reduced block sizes

**Files:** `src/gapfill.c:598–726`, `pdc/mfiles/shortgapfill/fit_trend.m:135–160`.

I would give this the highest priority among the unresolved numerical questions.

The implementation reproduces a complicated implementation-specific algorithm, including:

- Random sign-vector initialization.
- Rejection of parallel columns.
- Rejection against the previous sign matrix.
- Stable descending ordering.
- History-based index removal.
- Shrinking the number of active columns while retaining the original block size in some loop bounds.

The source of Octave 8.4's `normest1.m` is not in the supplied listings. I therefore cannot verify that every redraw condition and every early termination matches it.

**Test that would settle this:**

For each `n = 1:26`, test at least:

```matlab
R1 = eye(n);
R2 = diag(logspace(0,-12,n));
R3 = triu(ones(n));
R4 = triu(randn(n));
```

Also construct actual pivoted polynomial QR factors for:

- Consecutive cadences.
- Strongly clustered cadences.
- Large interior gaps.
- Nearly rank-deficient high-order fits.

For each matrix and each of several hundred fixed seeds, compare:

```matlab
s0 = rand("state");
c = condest(R);
s1 = rand("state");
```

against both the C estimate and its final RNG state.

Compare the next uniform draw as an independent check.

The especially useful dimensions are `2:10`, where the number of distinct sign patterns and the active block sizes are small enough that rejection and history-exhaustion paths are common.

A separate scalar helper test should include `R=0`: `gf_condest_upper` handles `n==1` before checking the diagonal for zero, at lines 600–601. The scalar expression produces `0*Inf`, i.e. NaN. Check Octave's `condest(0)` explicitly. This is not a normal constant-polynomial QR factor.

**Verified correct:** The inverse construction and transposed solve are mathematically consistent with an invertible upper-triangular input. That does not by itself establish the exact randomized iteration.

---

## 3.2 `tinv` table and the 10,000-degree-of-freedom boundary

**Files:** `src/octnum.c:401–409`, `tests/octave/gate3b/shims/polyconf.m:48–55`.

The included table was not supplied, so its contents cannot be reviewed.

The hardcoded value above the table is a normal critical value, not the mathematical Student critical value for arbitrary finite degrees of freedom.

However, that fact alone does **not** establish a C-versus-Octave bug: the target statistics package may itself switch to that approximation.

Test:

```matlab
df = [1 2 3 10 25 100 1000 9998 9999 10000 10001 20000];

for d = df
    fprintf('%d %s\n',d,num2hex(tinv(0.975,d)));
end
```

Compare the hexadecimal results directly with `on_tinv975`.

### Important DR25 bound

The 10,000 threshold appears unreachable in the ordinary reviewed DR25 call path.

The maximum adaptive correlation-window radius is:

\[
25\times5\times25=3125.
\]

The first two-sided attempt can include at most roughly 6,250 available samples in addition to the current gap region, which is unavailable.

If a subsequent attempt is needed, the previous attempt had at most two usable samples. Enlarging by one attempt adds at most 6,250 new cadences.

Consequently, an accepted window has at most approximately 6,252 available samples, and the polynomial degrees of freedom are below 10,000.

I would therefore **not** list the hardcoded large-`df` approximation as a DR25 defect without evidence that another call path reaches it.

The contents of the table below that threshold are much more important.

---

## 3.3 Compiler contraction and optimization

**Files:** `src/octnum.c:81–86, 392–397, 464–465, 532–539, 611–617, 659–662, 694–695`; `src/gapfill.c:145–149, 183–195, 368–374`.

Source-level ordering alone is insufficient to guarantee bitwise equivalence.

For example:

```c
v = v * xi + p[j];
```

can become a fused multiply-add, whereas the corresponding Octave expression can round the product before the addition.

A precise primitive test is:

```matlab
p = [1 + 2^-27, -1];
x = 1 - 2^-27;

polyval(p,x)
```

Separate multiplication and addition give zero. A fused operation gives `-2^-54`.

Compare against `on_polyval` built with the actual production flags.

I would make the following explicit requirements of the exactness build:

- No fast-math reassociation.
- Floating-point contraction disabled unless demonstrated equivalent.
- No flush-to-zero or denormals-are-zero mode unless Octave uses the same mode.
- A compatible BLAS and LAPACK ABI.
- Identical BLAS thread configuration.
- Matching FFTW planning settings.
- Recording CPU model, library versions and compiler flags in validation records.

For GCC/Clang, `-ffp-contract=off` is a sensible baseline.

The same consideration applies to compile-time simplification of `pow(x,2.0)` if the purpose of using `pow` is specifically to reproduce a library call rather than ordinary multiplication.

---

## 3.4 Spline solver dispatch on small and exactly structured systems

**File:** `src/octnum.c:480–545`.

The not-a-knot coefficient equations, end reconstruction and polynomial evaluation are structurally correct.

The remaining issue is whether Octave's sparse matrix classification always reaches the same LAPACK path as the C implementation, particularly for very small equally spaced data sets or spacing patterns that introduce exact zero off-diagonal entries.

Test all subsets with two through eight available samples from a short cadence grid:

```matlab
t = (1:12)';
```

Compare the spline at every missing point and at `0` and `13`. Include:

- Constant values.
- Exactly linear and quadratic data.
- Unequally spaced data.
- Large affine offsets plus small residuals.
- NaN ordinates, separately, for finding 3.

Compare bits, not merely interpolation accuracy.

The mathematical spline can be identical while the order of elimination changes last bits.

---

## 3.5 Singular and exceptional linear solves

**Files:** `src/octnum.c:176–295`.

The supplied code handles exact LU singularity using `dgelsd`. It does not reproduce every possible warning or conditioning-estimation path of Octave's dense solver.

The useful differential tests are:

```matlab
A1 = zeros(3);
A2 = ones(3);
A3 = diag([1 0 1]);
A4 = [1 1;1 1+eps];
A5 = [1 NaN;NaN 1];
A6 = [Inf 1;1 Inf];
A7 = [1 2;2 1];
```

Use both one and several right-hand sides. Compare the resulting values, exceptional-value classifications, and whether Octave chooses a least-squares recovery.

Also test the actual zero-signal prediction case:

```matlab
x = zeros(30,1);
g = false(30,1);
g(15:16) = true;

[y,a,lg,u,tr] = fill_short_gaps( ...
    x,g,[],false,P,ones(30,1),zeros(30,1));
```

This is more informative than arbitrary singular systems alone, because it exercises the interaction between undefined Burg reflection coefficients, the FPE minimum and the actual AR solve.

---

## 3.6 Very short and all-gap inputs

**Files:** `src/gapfill.c:909–958`, `src/octnum.c:643–670`, `fill_short_gaps.m:224–250, 520–531`.

The normal all-gap path in C will leave the gap mask set and consume no Gaussian samples, provided no correlation window can be constructed.

I would explicitly test the one-sample case against signal-1.4.5's `xcorr` and NASA's `endSamples` manipulation before claiming complete equivalence.

For `n = 1:12`, enumerate every logical gap mask, testing at least:

```matlab
astro = [];
astro = 0;
```

Use both constant and nonconstant inputs, and request `1`, `2`, `3` and `5` outputs.

Record not only returned arrays but whether the reference raises an error, returns an empty, or invokes a special branch. The `n=1` all-gap case is especially worth checking because the first and last gap are the same run.

This exhaustive test is small enough to be preferable to another large randomized sample.

---

# 4. MATLAB DR25 versus Octave: separate compatibility assessment

These differences must not be confused with errors in the C port. A perfect reproduction of the Octave execution can still differ scientifically from the original MATLAB run.

## 4.1 High — MATLAB and Octave RNG equivalence is not established

**Files:** `src/mex/gf_common.h:9–48`, `src/gapfill.c:619–635, 661–670, 1092–1097`, `fill_short_gaps.m:461–465`.

Octave's normal and uniform generator streams, initialization procedures, and random-number transformations are not generally interchangeable with those of MATLAB.

In particular:

- Using the same numeric seed is not an assurance of the same Gaussian samples.
- MATLAB's ordinary global random-stream arrangement need not reproduce Octave's separate uniform and normal state behavior.
- The random draws inside `condest` need not have the same effect on later `randn` calls.

Thus even an exactly reproduced Octave gap-noise sequence is not evidence that the filled samples equal the historical DR25 samples.

**Concrete test:** On the MATLAB release corresponding to the DR25 pipeline, record the output of:

```matlab
% Initialize using the actual pipeline's RNG initialization.

r1 = randn(1,1);
c  = condest(R);
r2 = randn(1,1);
```

Repeat under Octave, including a run without `condest`.

**Smallest fix:** Distinguish the two validation targets in the project documentation. For a MATLAB-reference comparison, capture actual MATLAB random draws and replay them through the C RNG callback interface. This separates RNG differences from differences in the numerical algorithm.

Without historical MATLAB state and generator behavior, the defensible target is algorithmic or statistical DR25 equivalence, not historical sample-by-sample identity.

---

## 4.2 Medium — `polyfit` pivoting differs from the MATLAB algorithm, and the shim repairs only part of the difference

**Files:**

- `src/octnum.c:353–383, 427–429`
- `tests/octave/gate3b/shims/polyconf.m:25–34`
- `pdc/mfiles/shortgapfill/fit_trend.m:135–154`

The `polyconf` stand-in correctly recognizes the issue with using an Octave pivoted QR factor as an unpermuted leverage factor. Recomputing an unpivoted QR from `S.X` is a sound correction for that purpose.

However, the polynomial coefficients and residual norm still come from Octave's pivoted fit. The condition estimate also still uses the pivoted `S.R`.

Changing the QR ordering changes rounded coefficients and residuals, and the resulting triangular factor is not guaranteed to give the same estimated one-norm condition number as MATLAB's unpivoted factor.

**Concrete test:** Use clustered and unevenly spaced cadence sets, for example:

```matlab
x = [1:20 100:105 500]';
y = 1 + 1e-3*sin(x/5) + 1e-7*cos(x);

for k = 0:20
    [p,S,mu] = polyfit(x,y,k);
    % Record p, mu, S.normr, S.R and condest(S.R).
end
```

Compare on the relevant MATLAB and Octave releases, paying particular attention to the order where `condest` crosses `1e6`.

**Smallest fix:** If MATLAB fidelity becomes the objective, provide a separate MATLAB-compatible polynomial-fit implementation, including its QR ordering and residual calculation. Do not change the current Octave-compatible path without revalidating it.

**Verified correct:** The present C implementation follows the supplied Octave shim's explicit unpivoted leverage-factor correction.

---

## 4.3 Medium — The robustfit stand-in's exact MATLAB scale and convergence behavior remains unverified

**Files:**

- `tests/octave/shims/robustfit.m:49–84, 88–118`
- `tests/octave/gate3b/shims/dfswitchyard.m:47–57`
- `src/gapfill.c:155–195`

The stand-in is a credible implementation of the documented robust regression algorithm, but MATLAB's documentation does not fully specify all numerical safeguards and special cases.

Particularly important are:

- Zero or nearly zero residual MAD.
- Exact polynomial data with a few outliers.
- Weighted fits losing rank.
- Weight vectors consisting almost entirely of zeroes and ones.
- The precise final robust scale formula in the relevant MATLAB release.
- Behavior at the iteration limit.

The assignment:

```matlab
if s == 0, s = 1; end
```

at shim line 58 deserves particular attention. It introduces an absolute scale of one in the original data's units. Zero median absolute residual does not imply that every residual is zero.

**Discriminating test:**

```matlab
X = ones(16,1);
y = [zeros(14,1);1;-1];

[b,s] = robustfit(X,y,'bisquare',4.685,'off');
```

Repeat after multiplying `y` by `1e-6` and by `1e6`.

Compare `b`, `s.w`, `s.mad_s`, `s.robust_s`, `s.ols_s` and `s.s` in MATLAB and the shim.

The failure mode is scientifically meaningful because `stats.s` feeds directly into the chunk AIC. A different scale estimate can change the selected polynomial order even when the regression coefficients look nearly identical.

**Smallest fix:** Obtain MATLAB golden outputs for these cases and adjust the shim only where they demonstrate a discrepancy. The corresponding C implementation must then be updated in lockstep.

I would not claim a specific proprietary MATLAB implementation defect solely from the supplied documentation.

---

## 4.4 `interp1` extrapolation

**Verified correct for the TPS spline call being reviewed** — `tests/octave/gate3b/shims/interp1.m:13–21` and `piecewise_robustfit_timeseries.m:133–135`.

The shim's addition of `'extrap'` to the method-only spline call addresses a real MATLAB/Octave difference. Extending the endpoint polynomial is the appropriate behavior for MATLAB's default spline extrapolation.

The explicit linear extrapolation value in the first pass of giant-transit detection is also reproduced correctly.

The later call at `identify_giant_transits.m:250` is intentionally different: it is a default linear interpolation without an explicit extrapolation value. It should not be converted to median extrapolation simply to make it agree with the first pass.

Remaining checks:

- MATLAB versus Octave cubic/spline coefficient rounding.
- MATLAB treatment of ordinate NaNs.
- Octave `NA` versus MATLAB ordinary `NaN` in out-of-domain linear interpolation.

The shim's references to other methods such as `makima` do not establish that the underlying Octave 8.4 implementation supports those methods. That is outside the supplied TPS spline call and is not a reason to reject this part of the port.

---

## 4.5 Statistical functions and numerical libraries

**Files:** `src/octnum.c:73–149, 401–409, 547–671`.

The C implementation intentionally targets the installed Octave statistics package and Octave's numerical library dispatch, not MATLAB's.

For example, the stated even-length median formula:

\[
a + \frac{b-a}{2}
\]

can have different rounding and overflow behavior from other mathematically equivalent midpoint formulas.

Likewise, differences in:

- MATLAB's variance computation.
- Student critical values.
- SVD thresholds and algorithms.
- FFT implementation.
- BLAS summation order.
- Savitzky–Golay coefficient construction.

can alter the last bits and occasionally flip the discrete choices in this algorithm.

I would settle their importance with MATLAB golden tests for the **resulting decisions**: selected polynomial order, detected transit mask, correlation-window size, selected AR order and filled sample value.

For this project those decisions are more informative than quoting the relative error of an isolated numerical primitive.

---

## 4.6 `statset` and `dfswitchyard`

**Verified correct for the limited internal consistency that can be checked from the listings.**

- The bisquare function and default tune in `dfswitchyard.m:26–34` agree with `robustfit.m:126–133`.
- The robust-scale expression in `dfswitchyard.m:47–57` agrees with `robustfit.m:109–118`.
- The `statset` field-merge logic implements its documented subset of nonempty-field overrides.

Neither `statset` nor `dfswitchyard` appears in the supplied direct short-gap computation chain. Their presence does not establish equivalence to MATLAB's full toolbox implementations, but I found no additional short-gap-specific defect in those two listings.

---

# 5. Recommended acceptance tests before the 200,000-star run

I would supplement the existing whole-star suite with the following small, deliberately adversarial numerical regression suite.

| Test family | Required comparison |
|---|---|
| Every logical gap mask for `n=1:12` | Outputs, dimensions, classes, errors, both RNG states |
| Leading, trailing and interior gaps of lengths 124, 125, 126 | Fill eligibility and RNG consumption |
| Several gaps separated by exactly one available sample | Availability and AR-window reuse |
| Constant and exactly polynomial data | AIC, rank, Burg degeneracy, fallback |
| NaNs at flagged and unflagged positions | Trend, masks, exceptional-value classifications |
| Long gaps containing entire shifted/unshifted chunks | Padding, concatenation, spline extrapolation |
| Giant transits touching either boundary | Padding and maximum-duration clipping |
| Transit duty cycles immediately below and above 0.2 | Repeat-pass behavior |
| `condest` matrices of sizes 1–26 over many seeds | Estimate and final uniform RNG state |
| All `tinv` table entries used by DR25 | Exact hexadecimal representation |
| Row vectors, numeric masks, short cadence and invalid parameter domains | Explicit decline or exact reference behavior |
| Forced failure after each type of RNG draw | Restored streams and successful M-file replay |
| Production compiler and library configuration | Primitive-level bitwise reproducibility |

I would also add a machine-readable summary to check mode, with separate counts for:

- Calls accepted by C.
- Calls declined before numerical processing.
- Calls declined after consuming random numbers.
- Value mismatches.
- Dimension/class mismatches.
- Exceptional-value mismatches.
- Uniform RNG mismatches.
- Gaussian RNG mismatches.

A reported result of “111 stars identical” is considerably more useful if it also establishes how many calls actually ran successfully through the C implementation and which numerical branches were covered.

---

# 6. The three issues I would fix first

### 1. Make the validation comparator genuinely exact

**`src/mex/fill_short_gaps.c:119–135`; `src/mex/identify_astrophysical_events.c:50–59`.**

This is first because the project depends on equivalence testing as its principal correctness argument. The comparator already misses a demonstrable output discrepancy. Fix dimensions, classes, complexity and exceptional-value representations, then rerun the existing randomized and whole-star comparisons.

### 2. Enforce the supported MEX input and parameter domain

**`src/mex/gf_common.h:50–68`; `src/mex/fill_short_gaps.c:35–79`; `src/mex/identify_astrophysical_events.c:19–38`.**

Require validated storage types, orientations, logical masks, long-cadence parameters and representable derived quantities. Decline everything else. This is a small change with broad benefits: it addresses several distinct correctness and reliability problems without complicating the numerical core.

### 3. Fix the NaN/spline discrepancy and add targeted numerical edge tests

**`src/octnum.c:480–545`; `src/gapfill.c:358–366, 919–924`.**

Start with the conservative fallback for NaN spline ordinates. Then explicitly test unflagged NaNs, entirely gapped chunks, end extrapolation and degenerate AR signals. Unlike most of the unsupported-configuration findings, this issue can occur with the exact DR25 parameter set.

**Bottom line:** I would retain the existing core implementation rather than rewrite it. The main indexing, fitting, transit-selection and AR logic is impressively faithful. The immediate need is to draw a precise boundary around the cases for which that implementation is valid, and to ensure that the comparison machinery is capable of proving the exactness being claimed.
