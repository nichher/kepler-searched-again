# Independent review: TPS whitening and single-event statistics

## Executive summary

The core numerical port is substantially correct by inspection. In particular, I did **not** find an off-by-one error in the ordinary circular median windows, wavelet shifts, pulse alignment, or super-resolution interleaving. The C code also faithfully reproduces several rather surprising behaviours of the NASA implementation.

I did find a definite quarter-layout rejection that is broader than the NASA behaviour, a discrepancy in duration-invalidity handling, and some important limitations to the numerical accuracy claim. There are also two particularly consequential defects in NASA's reflection routine that the port faithfully preserves.

| Area | Assessment |
|---|---|
| Ordinary quarter layout and extension | Verified correct, with an exception for `n_cad == F` |
| Reflection indexing | Verified correct against NASA; NASA itself has defects |
| Filter banks and wavelet shifts | Verified correct, subject to the missing `get(...,'nBands')` implementation |
| Moving circular MAD | Verified correct for ordinary finite inputs |
| Fast median mex | Verified correct numerically for the intended input domain; signed-zero exception |
| Bad-band replacement | Verified correct for finite, nondegenerate inputs |
| Polyfit pulses and super-resolution alignment | Verified correct mathematically |
| Correlation and normalization | Verified correct mathematically; numerical conditioning requires more testing |
| Positive-outlier identification | Verified correct against the stated `local_max` stand-in semantics |
| Invalid-result handling | **Not equivalent** |
| Uniform \(10^{-12}\) accuracy | **Not established by the supplied evidence** |

This is a source-level review of the supplied listings. I have not executed the code or the differential tests. I distinguish definite discrepancies from numerical risks and tests that still need to be run.

For brevity, below I use `wavelet/` for `common/mfiles/wavelet/@waveletClass/`, `super/` for `tps/search/mfiles/@superResolutionClass/`, and `tps/` for `tps/search/mfiles/`.

---

# 1. Findings in the C port

## P1. High — Valid multi-quarter inputs are rejected when total cadence count equals the extension length

**Files:**

- `src/whiten.c:397–400`
- `wavelet/private/extend_flux.m:57–75, 79–115`
- `wavelet/compute_statistics_time_series.m:86–90, 129–139`

The comment at `whiten.c:397–399` is incorrect for multiple quarters.

NASA tests:

```matlab
~isequal(size(extendedFlux),size(initialFlux))
```

It does **not** just compare the lengths.

For a column vector with `n_cad == F` and two observed quarters, the dimensions are:

```text
extendedFlux: F × 2
initialFlux:  F × 1
```

NASA therefore performs the per-quarter extension. The C implementation rejects the input unconditionally.

### Concrete input

```matlab
n = 4096;
q = [zeros(3000,1); ones(1096,1)];
flux = randn(n,1);
outlierIndicators = false(n,1);
```

Here:

- `n_cad = 4096`
- `F = 4096`
- `nq = 2`

NASA constructs a `4096 × 2` extended flux. C returns `-1`.

There is a second complication in NASA's handling of the pulse for this case, because the zero-padded pulse length also equals `length(quarterIdVector)`. NASA does not switch to `nQuarters = 1` at `extend_flux.m:64–68`.

However, in the example above, the complete nonzero pulse lies within the first quarter. The first pulse column therefore still contains the ordinary padded pulse, which is the column subsequently accessed through `s(:,iBand)`.

Consequently, this is not merely a refusal of an inherently broken NASA input.

### Smallest fix

Distinguish the single-quarter dimension collision from the multi-quarter case:

```c
if (nq == 0 || L->F != F ||
    (n_cad == F && nq == 1 && L->len[0] != F)) {
    wh_star_free(s);
    return -1;
}
```

Then explicitly test or implement NASA's special pulse-extension behaviour for `n_cad == F && nq > 1`.

At minimum, support that case when the first quarter contains the complete nonzero pulse at the original cadence positions. Do not silently assume this is true for every possible layout.

---

## P2. High — The C duration-invalidity rule is not NASA's duration-invalidity rule

**Files:**

- `src/whiten.h:90–98`
- `src/whiten.c:680–685, 692–699, 702–717`
- `super/set_hires_statistics_time_series.m:69–90`
- `tps/@tpsClass/compute_cdpp_time_series.m:411–427, 495–523`

The header claims that a nonfinite statistics output corresponds to the duration being marked invalid by `compute_cdpp_time_series`.

That is not generally true.

NASA's actual test is:

```matlab
nanPresent = any(isnan(correlationTimeSeries)) || ...
             any(isnan(normalizationTimeSeries)) || ...
             any(~isreal(cdppTimeSeries)) || ...
             any(isnan(cdppTimeSeries));
```

Two differences matter:

1. NASA checks the **first super-resolution phase**, not all three statistics series.
2. NASA does not explicitly test for infinity, despite the warning text saying that it does.

C checks all three phases:

```c
rc = any_nonfinite(corr_hr, 3 * (size_t)n) ||
     any_nonfinite(norm_hr, 3 * (size_t)n);
```

### Concrete scenarios

At the results-validation boundary:

| Scenario | NASA test | C `wh_hires` |
|---|---|---|
| Phase 1 correlation is `Inf`, other values finite | Does not explicitly reject it | Returns 1 |
| Phase 2 correlation is `NaN`, phase 1 finite | Does not inspect that correlation | Returns 1 |
| Phase 1 normalization is zero at an observed cadence | CDPP becomes `Inf`, not explicitly rejected | Returns 0 if other values are finite |
| Negative phase-1 normalization sum | Complex CDPP, normally invalid | NaN square root, returns 1 |

The last case is the one described in the header, and it is a reasonable equivalence for that particular failure. It does not justify the broader assertion.

For phase-specific negative normalization sums, also test Octave's complex-array narrowing behaviour when extracting the first column from the high-resolution matrix. The result may depend on whether the extracted array retains a complex representation.

### Smallest fix

Separate two concepts:

- `nonfinite_statistics`: a diagnostic on the C computation;
- `nasa_duration_invalid`: the actual reference decision.

Implement the latter in the results-assembly layer using the reference phase, CDPP construction, and gap masking in the same order as NASA.

If the project deliberately wants stricter rejection, retain it as an explicitly documented policy difference and count how many durations it affects.

**Do not describe the current return value as reproducing NASA's invalidity decision.**

---

## P3. Medium — Nonfinite handling is inconsistent across the port and is stricter than the reference in some entry points

**Files:**

- `src/whiten.c:393, 425–430, 446–456, 505, 532, 744–759, 848–850`
- `wavelet/set_extended_flux.m:60–65`
- `wavelet/set_outlier_vectors.m:80–84`
- `common/mfiles/stat_dsp/moving_circular_mad.m:80–89, 123–183`

There are three distinct behaviours here.

### A. The moving-MAD test hook rejects inputs that NASA can process

For example:

```matlab
x = [1; 2; Inf; 4; 5];
moving_circular_mad(x,3,1,false,false)
```

The circular median calculation yields:

```matlab
[2; 2; 4; 5; 4]
```

assuming the stated compiled median-filter behaviour.

C returns `-1` at line 850.

This is a definite difference in the advertised test-hook semantics, even though nonfinite raw flux is correctly rejected by both implementations.

### B. Nonfinite outlier fill values are treated differently

NASA checks the **number** of fill values but does not check their finiteness in the supplied routines.

For a single full-length quarter with one outlier whose replacement is `NaN`:

- the original flux is finite and passes `set_extended_flux`;
- NASA can propagate the nonfinite replacement through the whitening path;
- C rejects the entire star when checking `xw` at line 455.

A rejected star and an invalid duration are not necessarily equivalent results for the survey.

### C. Zero MAD can produce nonfinite outputs while returning success

Consider an identically zero quarter of length 4096.

The wavelet coefficients are zero, so:

```c
pow(0.0 / 0.6745, -2.0)
```

produces infinity under ordinary IEEE floating-point semantics.

The bad-band replacement does not necessarily resolve this. Reconstruction can then evaluate `0 * Inf`, producing NaNs, while `wh_whitened_flux` returns 0.

NASA has essentially the same numerical degeneracy. The problem in the C interface is that some nonfinite conditions are treated as errors, some as invalid durations, and some as successful outputs.

### Smallest fix

Define and document separate statuses for:

- invalid input;
- numerical failure of a duration;
- successful calculation.

For the moving-MAD test hook, either document its finite-input restriction or implement the reference fallback for nonfinite data.

For production, propagate a numerical-invalid status without silently discarding the entire target unless that is the intended reference behaviour.

Do **not** introduce a MAD floor merely to make the output finite: that changes the scientific algorithm.

---

## P4. Medium — The global even-window experiment switch can invalidate concurrent comparisons

**Files:**

- `src/whiten.h:40–42, 118–121`
- `src/whiten.c:50–51, 488–491, 855–858`

`g_median_odd_fix` is mutable process-global state, read separately for each band.

The header advertises sharing contexts across threads. That is reasonable for the FFT execution and immutable context data, but the median-window policy is not part of the context.

### Scenario

Run two concurrent validation jobs:

- Job A measures the production-compatible even-window behaviour.
- Job B measures the intended odd-window correction.

Both call `wh_set_median_odd_fix`.

The jobs cannot independently select their policies, and one coefficient computation can observe different policies in different bands.

This makes the scientific comparison unreliable even apart from C's concurrent-access semantics.

### Smallest fix

Put the policy in the context or pass it as an explicit computation option.

If the hook is only for separate, single-policy processes, the smallest change is to document that it must be set once before starting workers and never changed during execution.

---

## P5. Low — The public layout routine imposes label restrictions absent from NASA

**Files:**

- `src/whiten.c:155–164`
- `src/whiten.h:48–58`
- `tps/get_quarter_lengths.m:59–65`

NASA uses:

```matlab
observedQuarters = unique(intraQuarterCadenceIds);
observedQuarters = observedQuarters(observedQuarters ~= -1);
```

C additionally rejects labels below `-1` and above `1000000`.

Thus, a vector with valid groups labelled `1000001` and `1000002` is accepted by the supplied MATLAB routine but rejected by the C layout routine.

This is not a practical problem for actual Kepler quarter IDs.

### Smallest fix

Document the accepted label domain in `whiten.h`, or use sorted unique labels if the routine is intended to reproduce `get_quarter_lengths` for arbitrary integer labels.

I would not spend survey-compute engineering effort generalizing this unless the layout API is used elsewhere.

---

# 2. `median_filter_fast.c`: equivalence to NASA's mex

## P6. Low — Signed-zero outputs can differ, as the source comment acknowledges

**Files:**

- `src/mex/median_filter_fast.c:10–13, 65–69, 82–108`
- `tps/search/mex/median_filter.c:93–124`

This is a real bit-level difference, not just a theoretical possibility.

### Concrete input

```matlab
x = [-0.0; +0.0; +0.0; 1.0];
W = 3;
```

At the second output position, the window is:

```text
[-0, +0, +0]
```

NASA's quickselect swaps the first two elements during its partition operation and returns `-0`.

The fast implementation gives all zeros the same sorting key, preserves their original order through the stable radix sort, and selects `+0`.

Numerically the answers compare equal. Their sign bits differ.

### Smallest fix

No production change is necessary for this whitening path. The subsequent absolute value and inverse-square operation remove the observable distinction.

If bit-identical mex output is ever required, use the reference selection path for inputs containing negative zero, rather than claiming bitwise equivalence.

---

## Verified correct — Median window geometry, parity, padding, ties and ordinary infinities

**Files checked:**

- `src/mex/median_filter_fast.c:25–115, 118–134`
- `tps/search/mex/median_filter.c:70–132, 135–177, 182–216`

For the reported gcc/clang behaviour of the NASA binary, the replacement correctly implements:

\[
a=\left\lfloor\frac{W-1}{2}\right\rfloor,\qquad
c=W-1-a.
\]

The window at zero-based position \(i\) is:

\[
[i-a,\;i+c]
\]

with zero padding outside the input, and the selected zero-based rank is \(a\).

| Window | Samples used | Selected rank |
|---:|---|---:|
| 3 | \(i-1,\ldots,i+1\) | 1 |
| 4 | \(i-1,\ldots,i+2\) | 1 |
| 5 | \(i-2,\ldots,i+2\) | 2 |
| 6 | \(i-2,\ldots,i+3\) | 2 |

The following are verified correct by inspection:

- Even windows select the lower median, not the average.
- The extra sample for even windows is on the **right**.
- Both edges receive zeros in the correct positions.
- The Fenwick tree is initialized with the first complete padded window.
- Each slide removes the outgoing rank and inserts the correct incoming rank.
- Equal nonzero values may receive different ranks, but this cannot change the selected numerical value.
- The floating-point key mapping orders finite values and infinities correctly.
- The NaN fallback reconstructs each window in the same order and reproduces NASA's quickselect statements.

I found no additional ordinary-value discrepancy in the fast selection algorithm.

This conclusion assumes the intended real, full, double-column input domain, IEEE double arithmetic, and compilation preserving NaN and signed-zero semantics.

### Regression tests I would retain

```matlab
[2; 3; 4; 1; 5]                  % distinguish W=4 from W=3
[1; 1; 1; 1; 1; 1]             % ties
[-Inf; -1; 0; 1; Inf]           % infinities
[-0.0; +0.0; +0.0; 1.0]        % signed zeros
[3; NaN; 1; 2; 4; 5]           % NaN order
```

For NaN tests, compare the output NaN mask as well as the non-NaN values. Do not use a norm of the output difference as the sole assertion.

---

# 3. Numerical accuracy and conditioning

## N1. High — The reported \(10^{-12}\) agreement is not a uniform error bound

**Files:**

- `src/whiten.c:366–378, 450–462, 505, 655–682`
- `wavelet/overcomplete_wavelet_transform.m:94–103`
- `common/mfiles/stat_dsp/circfilt.m:47–50`

The C implementation uses real-to-complex and complex-to-real FFTW transforms with half spectra.

NASA's MATLAB/Octave code constructs the full products and evaluates:

```matlab
real(ifft(...))
```

The two formulations are mathematically equivalent for Hermitian spectra. They are not guaranteed to have the same rounding errors.

For ordinary well-conditioned data, this is not concerning. The more important issue is what happens **after** the transform.

Whitening coefficients are:

\[
w=\left(\frac{m}{0.6745}\right)^{-2}.
\]

For a small perturbation in the selected MAD:

\[
\frac{\delta w}{w}\approx -2\frac{\delta m}{m}.
\]

Thus an absolute FFT difference of \(10^{-16}\) in a band whose relevant MAD is \(10^{-9}\) can produce a relative coefficient difference of order \(10^{-7}\). This is an illustration of conditioning, not a measured error for this code.

A smooth signal plus a large isolated excursion is a particularly useful case because the exact high-frequency response of a short filter is localized, whereas numerical FFT residuals are not.

### Test that would settle the practical importance

Use one complete quarter, avoiding reflection as a confounder:

```matlab
rng(1729);
F = 8192;

for noise = [1e-3 1e-6 1e-9 1e-12]
    x = noise * randn(F,1);
    x(2048) = x(2048) + 1;
    % Compare OWT, MAD, coefficients, and SES separately.
end
```

Repeat with the excursion marked as an outlier and replaced by an ordinary noise sample. That separates errors in the whitening input from those in the correlation input.

Also test:

```matlab
t = (0:F-1)';
x = sin(2*pi*t/F) + 1e-10*randn(F,1);
```

The relevant measurements are:

- absolute OWT error by band;
- relative MAD and whitening-coefficient error;
- disagreements in bad-band classification;
- absolute SES error;
- disagreements in positive-outlier masks.

### Smallest fix

Keep the optimized real-transform implementation for normal data, but add the conditioning tests above before promising a uniform tolerance.

If they reveal material discrepancies, add a reference-compatible full-complex FFT path for diagnosis or exceptionally ill-conditioned cases.

Do not change the scientific whitening rule to suppress the discrepancy.

---

## N2. Medium — The bad-band decision is discontinuous and can magnify small numerical differences

**Files:**

- `src/whiten.c:508–530`
- `wavelet/set_whitening_coefficients.m:124–142`

The formula is ported correctly. The issue is the discontinuity in:

```c
mean[b] - overall > 6.0 * sd
```

Crossing this threshold replaces **every coefficient in the band** with a constant.

Even when the initial numerical discrepancy is tiny, the final discrepancy need not be tiny.

There is an additional numerical concern in the band means:

```c
double sum = 0.0;
for (int k = 0; k < F; k++) sum += wb[k];
```

A conventional sequential binary64 sum of 8192 nonnegative terms has a worst-case relative rounding bound of roughly:

\[
\gamma_{8191}
\approx 9.1\times10^{-13}.
\]

This is a worst-case bound, not an expected error, and it is not itself a difference from Octave. Whether it becomes a difference depends on the summation order and implementation used by the reference.

Parallel GPU reductions are particularly unlikely to reproduce the same order automatically.

### Concrete scenario

Construct a synthetic coefficient fixture with nonsuspect band means:

```text
1, 2, 3, 4, 5, 6
```

Then:

```text
overall median = 3.5
MAD            = 1.5
scaled MAD     = 2.2239
threshold      = 16.8434
```

A suspect band whose mean is immediately above or below `16.8434` can switch between retaining its time-dependent coefficients and being replaced by `3.5`.

### Smallest fix

Record and compare the bad-band masks in the validation suite, not only the final numerical norms.

Also record the decision margin:

```c
margin = mean[b] - overall - 6.0 * sd;
```

Where decisions disagree, reproduce Octave's actual reduction order before considering alternative summation algorithms.

Compensated summation may improve mathematical accuracy but is **not necessarily** the right fix for reference fidelity.

---

## N3. Medium — FFT normalization can suffer cancellation despite being nonnegative in exact arithmetic

**Files:**

- `src/whiten.c:642–670, 680–682`
- `wavelet/compute_statistics_time_series.m:135–152`

Every exact normalization contribution is a circular convolution of two nonnegative arrays:

- squared pulse wavelet coefficients;
- inverse-variance weights.

Its exact value is nonnegative.

A frequency-domain convolution, however, obtains individual output samples through additions and subtractions of oscillatory terms. With strong variation in weights, a small local normalization sum can be overwhelmed by numerical error from much larger contributions elsewhere.

This can produce a small negative result before the square root.

The C implementation appropriately does not silently clamp such values. The concern is that the real-FFT path and Octave's complex-IFFT path may disagree on which side of zero the result falls.

### Test

Use `wh_statistics` with externally supplied, positive weights spanning increasing dynamic ranges. For example:

```matlab
w = ones(F,nBands);
w(1:64,1) = 1e12;
```

Sweep the high weight through `1e6`, `1e10`, `1e14`, and `1e18`, and compare:

1. the unsquared normalization sums;
2. the reference complex/real classification;
3. the C numerical status;
4. the minimum normalization sum at observed cadences.

Use a direct time-domain convolution for a few selected positions as a higher-confidence diagnostic.

### Smallest fix

Expose the pre-square-root minimum and its location in a diagnostic build.

If this is observed on production stars, use a reference-compatible recomputation for affected durations. A blanket `sqrt(max(x,0))` would change the algorithm and obscure a potentially important mismatch.

---

## Verified correct — There is no obvious accumulation over the full mission length

The transforms and statistics are calculated independently per quarter. The correlations are accumulated over only `nb - 1` bands, not over all preceding cadences.

For the common case \(F=8192\), \(L=12\), the C code uses 11 bands and sums 10 of them for statistics.

The principal numerical risks are therefore:

- FFT roundoff and cancellation;
- inverse-square amplification;
- band-level reductions and threshold decisions;
- discontinuous outlier decisions.

I do not see a mechanism in the supplied code for ordinary roundoff to accumulate progressively through all 70,000-plus mission cadences.

Also, the filter spectra are rebuilt from fixed filters, not repeatedly updated from one star to the next.

---

# 4. Allocation and implementation reliability

## Verified correct — Ordinary allocation-failure cleanup in `whiten.c`

I checked the allocation and cleanup paths in:

- context creation: `src/whiten.c:95–147`;
- layout construction: `160–197`;
- reflection: `215–240, 247–273`;
- radix sorting: `277–300, 349–360`;
- star initialization: `389–468`;
- whitening coefficients: `473–535`;
- spline construction: `544–578`;
- statistics: `617–689`;
- reconstruction: `725–762`;
- haircut: `768–843`;
- test hooks: `848–891`.

For ordinary supported Kepler dimensions, the temporary allocations are generally checked, and the failure paths consistently release the allocations made by the routine.

In particular:

- Partial context construction is cleaned up through `wh_ctx_free`.
- The allocation failure paths in `wh_star_init` release both temporary and star-owned buffers.
- `statistics_multi` releases its scratch FFT buffers on failure.
- The additional haircut allocations are cleaned up on the visible failure paths.

I did not find a normal allocation-failure leak in those paths.

### Remaining defensive requirements

For a reusable numerical API, I would make the following contracts explicit before treating it as production-ready:

- Validate dimensions and representability before constructing allocation sizes or converting floating-point configuration values to integer widths.
- Define the accepted input representation of `median_filter_fast` explicitly, rather than relying on the calling m-file to supply real, full, double-column data.
- Verify Octave 8.4's `mxCalloc` failure contract. The mex uses the MATLAB-managed allocator without local failure checks (`src/mex/median_filter_fast.c:53–62, 72–81`). Whether explicit checks are required depends on whether the target runtime reports an allocation error by nonlocal exit or by returning a null pointer.
- Keep FFTW planning and destruction serialized, with execution workers finished before destroying their shared contexts.

I would also run ordinary fault-injection tests for each allocating routine and confirm that the caller discards partially produced outputs whenever a routine reports failure.

---

# 5. Bugs in NASA's implementation itself

These should be recorded separately from port regressions. In most cases, the C implementation is correct to preserve them for the validated reproduction.

## A1. High — Reflection includes samples from the gaps as though they were observed data

**File:** `tps/fill_missing_quarters_via_reflection.m:117–127, 131–141, 155–166`

**Port:** `src/whiten.c:243–269`

NASA uses:

```matlab
leftDataLocation = [extendedGapLocations(iGap,2) ...
                    extendedGapLocations(iGap+1,1)-1];

rightDataLocation = [extendedGapLocations(iGap+1,2)+1 ...
                     extendedGapLocations(iGap+2,1)];
```

The first endpoint of the left data segment is the **last sample of the preceding gap**.

The last endpoint of the right data segment is the **first sample of the following gap**.

For an observed segment of length \(L\) followed by a zero-initialized extension, the reflected pattern therefore has segment length \(L+1\), not \(L\).

The C implementation explicitly reproduces this using `m = len + 1`.

### Concrete input

```matlab
F = 64;
L = 10;
x = [ones(L,1); zeros(F-L,1)];
g = [false(L,1); true(F-L,1)];
y = fill_missing_quarters_via_reflection(x,g);
```

The observed data are identically one. A reflection of the observed data alone should remain identically one.

Instead, repeated reflection introduces zeros from the original gap. For example, the eleventh and twelfth reflected samples on the left come from the gap endpoint rather than observed data, in a region where the left taper still has unit weight.

This matters particularly for short observed quarters extended to a power of two determined by another, much longer quarter.

### Smallest fix in NASA

Exclude adjacent gap samples from the data windows while treating the artificial outer boundaries separately:

```matlab
leftStart = previousGapEnd + 1;
rightEnd  = nextGapStart - 1;
```

### Port recommendation

Preserve the current C behaviour in compatibility mode. Add the corrected behaviour only as a separately measured scientific experiment.

---

## A2. High — The sigmoid reflection weights do not always sum to one

**File:** `tps/fill_missing_quarters_via_reflection.m:187–195, 216–217, 232–267`

**Port:** `src/whiten.c:215–240, 261–269`

NASA forms the right taper and obtains the left taper by reversal:

```matlab
leftWeight = flipud(narrow_sigmoid(thisGapLength));
rightWeight = narrow_sigmoid(thisGapLength);
```

This works only if the sigmoid construction has exact complementary symmetry.

But `narrow_sigmoid` independently rounds the central and outer lengths, then adds or removes samples starting at the **left** endpoint. An odd correction breaks that symmetry.

### Concrete input

Use a gap of length 21:

```matlab
F = 4096;
L = F - 21;
x = [ones(L,1); zeros(21,1)];
g = [false(L,1); true(21,1)];
y = fill_missing_quarters_via_reflection(x,g);
```

The sigmoid construction gives:

```text
nSigmoidPoints = round(21 × 0.1)  = 2
onesLength     = round(21 × 0.45) = 9
initial length = 20
pointsOff      = 1
```

The routine prepends a zero. The right taper becomes:

```text
10 zeros, sigmoid(-10), sigmoid(10), 9 ones
```

At the central sample, both the left and right weights are `sigmoid(-10)`.

Their sum is:

\[
\frac{2}{1+\exp(10)}
\approx 9.07957374\times10^{-5}.
\]

Both reflected signals are exactly one at that position. Nevertheless, the filled value is approximately `0.0000908`, instead of one.

This is independent of finding A1: the gap is sufficiently short that the reflected samples do not reach the accidentally included gap endpoints.

Other lengths can produce a weight sum greater than one.

### Smallest fix in NASA

```matlab
rightWeight = narrow_sigmoid(thisGapLength);
leftWeight = 1 - rightWeight;
```

That at least preserves constants exactly up to ordinary floating-point rounding.

If symmetric taper placement is also necessary, construct a symmetric complementary pair explicitly.

### Port recommendation

Again, preserve the existing behaviour for baseline validation. This is a strong candidate for a separate study of artificial wavelet power near quarter boundaries.

---

## A3. High — Positive-outlier spike widening uses the count of threshold crossings as the length of the light curve

**File:** `tps/@tpsClass/compute_cdpp_time_series.m:562–565, 625–659`

**Port:** `src/whiten.c:798–835`

NASA assigns:

```matlab
nCadences = length(aboveThresholdIndices);
```

It later uses that variable as if it were the length of `whitenedFlux`:

```matlab
if isequal(chunkEnd,nCadences)
    spikeEnd = nCadences;
...
    spikeEnd = min(chunkEnd + NUM_PAD_CADENCES,nCadences);
```

### Concrete input

A 100-cadence light curve with:

```matlab
wf = zeros(100,1);
wf(48) = -1;
wf(50) = 10;
wf(52) = -1;

flux = zeros(100,1);
flux(50) = 10;

threshold = 5;
```

Under the stated local-maximum rule, cadence 50 passes the positive-outlier test.

There is only one above-threshold cadence, so NASA's `nCadences` is 1.

There are no positive flux differences after the spike. The fallback therefore computes:

```matlab
spikeEnd = min(50 + 10, 1);
```

giving `spikeEnd = 1`.

The intended widening interval is empty because its end precedes its start. The initially detected spike remains marked, but the expected surrounding range is not added.

### Smallest fix in NASA

Use two variables:

```matlab
nCadences = length(whitenedFlux);
nAboveThreshold = length(aboveThresholdIndices);
```

Use `nAboveThreshold` for the candidate loop and `nCadences` for all light-curve bounds.

**The C implementation correctly reproduces NASA's existing bug.**

---

## A4. Medium — Missing upstream or downstream minima are replaced by an unrelated minimum

**File:** `tps/@tpsClass/compute_cdpp_time_series.m:591–615`

**Port:** `src/whiten.c:787–795`

NASA masks the wrong-direction minima by dividing distances by zero:

```matlab
[~,nearestDownstreamMin] = min(absDistanceVector./downstreamMin);
```

If no minimum lies downstream, all distances in that direction become infinity.

The minimum of a nonempty all-infinity vector still has an index: the first one.

Thus the later `isempty` check does not detect the missing direction.

### Concrete input

```matlab
wf = [0; -1; 0; 10; 0];
threshold = 5;
```

There is an upstream negative minimum but no downstream negative minimum.

NASA can use the upstream minimum for **both** comparisons and accept the spike despite the stated requirement for upstream and downstream minima.

Conversely, an unusually deep first minimum can cause a late spike to be rejected for a reason unrelated to its immediate neighbourhood.

### Smallest fix in NASA

Check directional availability before selecting the minima:

```matlab
if ~any(upstreamMin) || ~any(downstreamMin)
    continue;
end
```

Alternatively, explicitly specify a one-sided edge policy if that is scientifically intended.

The C implementation reproduces the existing first-minimum behaviour correctly.

---

## A5. Medium — The intended odd-window correction in NASA's mex has undefined C behaviour

**File:** `tps/search/mex/median_filter.c:140–143`

```c
windowSize = windowSize--;
```

This is not a portable implementation of decrementing an even window.

The current C port correctly targets the reported behaviour of the compiled reference, rather than assuming the apparent intent.

### Concrete input distinguishing the two behaviours

```matlab
x = [2; 3; 4; 1; 5];
W = 4;
```

At output position 2:

- unchanged `W=4` selects the lower median of `[2,3,4,1]`, giving `2`;
- corrected `W=3` selects the median of `[2,3,4]`, giving `3`.

This affects the production whitening configuration because nearly all windows after the first band are even.

### Smallest fix in NASA

For the intended odd-window behaviour:

```c
if (windowSize % 2 == 0)
    --windowSize;
```

For preservation of the measured reference behaviour, remove the decrement entirely and explicitly document the lower-median rule.

The intended fix and the compatibility fix are different changes.

---

## A6. Medium — The invalid-result test does not check what its warning claims

**File:** `tps/@tpsClass/compute_cdpp_time_series.m:495–523`

As described in P2, the warning claims to detect:

```text
Nan or Inf or Complex numbers
```

but the condition does not explicitly check infinity and inspects only the base statistics series.

An observed cadence with finite correlation and zero normalization can give infinite CDPP without satisfying the predicate.

The routine also computes SES summary statistics and RMS CDPP before performing this validity test.

### Smallest fix in NASA

Define the desired validity policy explicitly and apply it before computing summary statistics.

A corrected policy would ordinarily check all relevant phases and require finite CDPP and normalization at observed cadences. Inter-quarter gaps must be excluded from any positivity requirement on normalization.

For the reproduction project, this belongs on the NASA-bug list rather than being silently corrected in the port.

---

## A7. Low — Replacing outlier vectors with an empty set can leave stale whitening coefficients

**File:** `wavelet/set_outlier_vectors.m:71–78, 99–104`

The no-outlier branch returns before clearing existing coefficients.

### Scenario

1. Compute whitening coefficients using outlier-free flux.
2. Reuse the wavelet object.
3. Set all outlier indicators to false.
4. Read the existing whitening coefficients without another call to `set_extended_flux`.

The object can still contain coefficients computed with the previous outlier replacements.

### Smallest fix

Move coefficient invalidation before the no-outlier early return.

This is low severity for the supplied DR25 path because `compute_cdpp_time_series.m:325` creates a new object, and `set_extended_flux.m:129–131` independently clears the coefficients.

---

# 6. Detailed coverage of the remaining algorithms

## Quarter grouping and outlier replacement — verified correct

**Files:**

- `src/whiten.c:152–191, 402–445`
- `tps/get_quarter_lengths.m:59–65`
- `wavelet/set_extended_flux.m:95–115`
- `wavelet/private/extend_flux.m:79–112`
- `wavelet/private/remove_outliers.m:50–60`

Apart from P1 and P5:

- Observed quarter labels are sorted numerically.
- Label `-1` is excluded.
- Quarter lengths count matching cadences, not the distance between the first and last cadence.
- Discontiguous occurrences of the same label are gathered in cadence order.
- The extension length is the next power of two of the longest observed quarter.
- Fill-value indexing advances even for outliers dropped because they belong to inter-quarter gaps.
- Outliers are suppressed while forming reflected padding.
- Original outlier values are restored in the correlation input.
- Replacement values are used in the whitening input.
- A quarter already of length `F` is copied without reflection.

In particular, the advancement of `k` at `whiten.c:427` is correct. Moving that increment inside the `qlabel[i] != -1` branch would misalign later fill values.

---

## Reflection implementation — verified correct against NASA

**Files:**

- `src/whiten.c:202–273`
- `tps/fill_missing_quarters_via_reflection.m:94–166, 179–217, 232–285`

The C reflection construction correctly represents the middle copy of the triplicated time series without materializing the other copies.

Checked:

- Initial reversal direction on both sides.
- Alternating repeated reflections.
- Final reversal of the right fill.
- Inclusion of NASA's two unintended gap endpoints.
- Linear weights for gaps shorter than 20.
- Sigmoid weights for gaps of length 20 or greater.
- Alternating padding and trimming, beginning on the left.
- The singleton `linspace` case: the sole value is the second endpoint.

Exact last-bit agreement of the sigmoid's colon-generated coordinates and `exp` values remains a platform-dependent matter. I would test gaps `1:40` exhaustively, then the actual observed extension lengths from the target catalog.

---

## Filter-bank construction and wavelet transforms — verified correct mathematically

**Files:**

- `src/whiten.c:71–135, 366–378`
- `wavelet/set_filter_banks.m:74–124`
- `wavelet/overcomplete_wavelet_transform.m:89–103`

Checked:

- Alternating signs in the reversed analysis high-pass filter.
- Synthesis filter reversals.
- Multiplication by the accumulated low-pass response before updating that response.
- Frequency-domain decimation by selecting zero-based even bins and repeating.
- Last-band substitution of unity for the high-pass response.
- Forward OWT phase shifts.
- FFTW inverse normalization by `1/F`.

The C shift:

```c
(L - 1) << (si - 1)
```

matches:

```matlab
filterLength * 2^(shiftIndex-1) - 2^(shiftIndex-1)
```

The resulting use of `tr[(k+sh) mod F]` has the correct sign for NASA's negative `circshift`.

### Unsettled: band count

NASA obtains the count through:

```matlab
get(waveletObject,'nBands')
```

at `set_filter_banks.m:70–72`. The corresponding getter is not supplied.

C uses `whiten.c:93`:

\[
n_b=\log_2 F-\lfloor\log_2 L\rfloor+1.
\]

For `L=12`, the expected regression cases are:

| F | C band count |
|---:|---:|
| 16 | 2 |
| 32 | 3 |
| 128 | 5 |
| 256 | 6 |
| 512 | 7 |
| 1024 | 8 |
| 2048 | 9 |
| 4096 | 10 |
| 8192 | 11 |
| 16384 | 12 |

Compare these directly with the getter and `size(H,2)`. The reported whole-star agreement is evidence that the common sizes agree, but the missing getter prevents an independent verification of the general formula.

---

## Moving circular MAD — verified correct for finite, nondegenerate column vectors

**Files:**

- `src/whiten.c:321–360, 483–505, 848–872`
- `common/mfiles/stat_dsp/moving_circular_mad.m:113–190`

The subtle point is the **two-pass** median calculation when median subtraction is enabled.

NASA first computes a moving median, then applies another moving median to the absolute sample-by-sample deviations from that moving median.

The C implementation does the same. It does not incorrectly compute the median absolute deviation about a single median shared by the entire current window.

The circular shortcut is valid even for even windows. The greatest required forward reach across both moving-median passes is:

\[
2c=
\begin{cases}
W-1,&W\text{ odd}\\
W,&W\text{ even}.
\end{cases}
\]

NASA appends exactly `W` samples, so the last retained output has sufficient circular context even in the even-window case.

Also verified:

- The `navg < n` branch is chosen **before** applying the 9000-sample limit.
- Windows of length at least the series length use the whole-series median.
- Whole-series even medians average the two middle values, unlike the moving mex.
- Median subtraction applies only to the final wavelet band.
- Scaling uses `0.6745` before the inverse-square operation.
- There is no decimation in the active whitening configuration.

An important regression case is:

```matlab
n = 16384;
navg = [8999 9000 9001 16383 16384 16385];
```

The transition from `16383` to `16384` is not simply another application of the 9000 cap.

---

## Bad-band rule — verified correct for ordinary finite inputs

**Files:**

- `src/whiten.c:507–530`
- `wavelet/set_whitening_coefficients.m:122–142`

The C implementation correctly uses:

- the arithmetic mean of each band's inverse-variance coefficients;
- the median across nonsuspect band means;
- median absolute deviation rather than mean absolute deviation;
- scale `1.4826`;
- support `100 × 2^iBand`;
- `>= F` for suspect classification;
- strict `>` for the replacement threshold;
- per-quarter replacement;
- constant replacement of the entire bad band.

For `F=8192`, bands 1–6 are nonsuspect and bands 7 onward are suspect. The C indices reproduce that partition.

### Unsettled: quarters with `F <= 128`

At these sizes every band is suspect. NASA consequently evaluates `median` and `mad` on an empty set.

C leaves `overall` and `sd` as NaN and performs no replacement.

The exact reference outcome depends on the active Octave/statistics implementations of `median([])` and `mad([],1)`.

Test:

```matlab
which median
which mad

median(zeros(1,0))
mad(zeros(1,0),1)
```

Then run a complete `F=128` wavelet fixture.

If the active Octave functions throw an error, C's successful result is a discrepancy. If they return NaN, the C no-replacement behaviour is consistent.

I would not guess which implementation is active without the package-resolution output.

---

## Trial transit pulses — verified correct mathematically

**Files:**

- `src/whiten.c:21–48, 540–606`
- `tps/load_master_pulse_polyfit.m:52–154`
- `super/set_trial_transit_pulse.m:64–76, 99–117`
- `tps/@tpsClass/compute_cdpp_time_series.m:314–322`

The implementation uses the correct 103-point symmetric model, sampling grid, negative minimum normalization, and phase construction.

I checked the derivation of the not-a-knot spline. For unit-spaced knots, eliminating the endpoint second derivatives gives the stated boundary values:

\[
M_1=y_2-2y_1+y_0,
\]

and the symmetric expression at the other end.

The remaining tridiagonal equations, elimination, back-substitution, reconstructed endpoint derivatives, and cubic evaluation are consistent.

The three pulse lengths are:

```text
width, width + 1, width + 1
```

The first-sample fractions are:

```text
1, 2/3, 1/3
```

and the last-sample fractions are:

```text
0, 1/3, 2/3
```

including the correct duplication of the leading or trailing cadence before attenuation.

The C implementation correctly computes the fractions through the same subtraction and division expressions as the reference, rather than assuming that every mathematically equal fraction has identical binary rounding.

The width and variance-window expressions are also correct for finite, representable configuration values:

```matlab
round(cadencesPerHour * duration)
floor(width * multiplier)
```

I would compare `wh_trial_pulses` against Octave for every integer width `1:64`, not just the configured durations. That covers both parities and many different grid spacings. The actual list produced by `compute_trial_transit_durations` is not supplied.

---

## Statistics, super-resolution and reconstruction — verified correct mathematically

**Files:**

- `src/whiten.c:617–719, 725–759`
- `wavelet/compute_statistics_time_series.m:84–155`
- `super/set_statistics_time_series_shift_length.m:59–62`
- `super/set_hires_statistics_time_series.m:65–93`
- `wavelet/reconstruct_time_series_from_wavelets.m:75–90`
- `wavelet/private/extract_flux.m:50–59`

Checked:

- Pulse zero-padding to the extended length in the ordinary layout.
- Use of original flux coefficients for correlation.
- Reversal of the pulse wavelet coefficients before convolution.
- Squaring before convolution for normalization.
- Exclusion of the final DC-containing band from statistics.
- Inclusion of that band in whitened-flux reconstruction.
- Band weights \(2^{-iBand}\) in statistics.
- Positive shift of the statistics series, implemented through source index `i-sl`.
- Square root after summing the normalization contributions.
- Zero outputs at `-1` cadences.
- Reconstruction's second negative wavelet shift.
- Reconstruction's positive final shift of `filterLength-1`.
- Reconstruction's repeated final-band scale factor.

All three pulse phases use:

```c
width / 2 + 1
```

This is correct for positive integer widths, including when the shifted pulses have `width+1` samples.

The final interleaving:

```c
corr_hr[3*t + j] = cc[j*n + t];
```

correctly matches MATLAB's transpose followed by `(:)` for real-valued statistics.

I found no missing one-cadence correction in the correlation convention.

---

## Positive-outlier search — verified correct against the stated stand-in

**Files:**

- `src/whiten.c:765–843`
- `tps/@tpsClass/compute_cdpp_time_series.m:553–670`

Checked:

- Inclusive `>= threshold`.
- Minima selection through maxima of the negated flux.
- Removal of strictly positive minima.
- First-minimum tie behaviour.
- Empty minima handling.
- Strict comparison against both minimum depths.
- Grouping contiguous positive candidates.
- Selection of the earlier of the last two negative flux differences.
- Selection of the last of up to three subsequent positive differences.
- The one-sample adjustment after the downstream `find`.
- The 10-cadence fallback and 30-cadence extent conditions.
- The erroneous threshold-count-based boundary handling.
- Preservation of the original candidate mask when widening produces an empty interval.
- Sorted zero-based output indices.

The complete iterative haircut is not implemented in the supplied C files. NASA's outer loop at `compute_cdpp_time_series.m:373–401` additionally removes already processed candidates, fills new candidates, rebuilds the wavelet object, and repeats for the first duration.

The surrounding C caller must reproduce those operations. I cannot verify that integration here.

---

# 7. Octave versus MATLAB / historical DR25

These are separate from agreement between the C implementation and the current Octave reference.

## H1. High historical uncertainty — The original MATLAB mex's even-window behaviour is not established

**Files:** `tps/search/mex/median_filter.c:140–143`, `src/whiten.h:118–121`

The problematic expression is in compiled C, not in MATLAB syntax.

Running the same source under Octave and MATLAB does not establish that the production DR25 binary made the same compiler-dependent choice.

The fast median implementation reproduces the **observed current compiled behaviour**, which is the right baseline for the rewrite. That is distinct from demonstrating what the historical DR25 binary did.

**What would settle it:** run the distinguishing four-sample-window fixture from A5 against the historical compiled mex, or obtain evidence of the original compiler, build configuration, and resulting machine-code behaviour.

If that binary is unavailable, report both policies in a sensitivity study.

---

## H2. Medium historical uncertainty — `local_max` stand-in edge and plateau semantics

**Files:** `src/whiten.c:765–781`, `tps/@tpsClass/compute_cdpp_time_series.m:573–579`

The supplied C code implements an interior maximum with:

```text
x[i] > x[i-1] && x[i] >= x[i+1]
```

This chooses the first member of a flat maximum and excludes endpoints.

The actual stand-in and the original MATLAB function are not supplied, so I cannot independently certify that all three implementations agree.

**What would settle it:** compare the returned indices from both environments using:

```matlab
[0; 1; 1; 0]
[1; 0; 0; 1]
[0; 1; 1; 1; 0]
[1; 1; 1; 1]
[0; 1; NaN; 1; 0]
```

Also test the negated versions through the complete positive-outlier routine. This is particularly relevant because the extracted whitened flux contains runs of exact zeros at inter-quarter gaps.

---

## H3. Medium historical uncertainty — Filter generation and spline implementation are not guaranteed bit-identical across environments

**Files:**

- `src/whiten.c:12–18, 543–587`
- `tps/@tpsClass/compute_cdpp_time_series.m:255–258`
- `super/set_trial_transit_pulse.m:72–76`

The choice to capture all 12 filter coefficients from the actual Octave reference at round-trip precision is sensible.

It should not, however, be assumed that generating the same Daubechies filter through the original MATLAB numerical implementation produces bit-identical taps.

Similarly, MATLAB and Octave may solve and evaluate mathematically equivalent not-a-knot splines with different rounding orders.

**What would settle it:**

1. Export the 12 taps in hexadecimal floating-point representation from the original MATLAB environment.
2. Export every configured pulse phase from that environment.
3. Compare against the Octave-generated tables and the C implementation.
4. Separate differences attributable to constants from those attributable to FFT execution.

These are validation uncertainties, not established defects in the current C formulas.

---

# 8. Additional regression suite before the survey run

The existing whole-star results are encouraging. I would supplement them with a relatively small deterministic suite designed to cross the code's mathematical branch boundaries.

| Fixture | Purpose |
|---|---|
| Quarter lengths `4095, 4096, 4097` | Power-of-two transition |
| `n_cad=4096`, quarter lengths `3000,1096` | P1 dimension collision |
| One observed quarter plus leading/trailing `-1` labels | Extraction alignment |
| Outliers immediately before, inside and after a `-1` gap | Fill-value ordering |
| Reflection gaps `1:40` with constant input | Singleton, taper transition and A2 |
| `F=64, len=10`, constant input | Repeated reflection and A1 |
| MAD windows `3,4,5,6,n-1,n,n+1` | Parity and global transition |
| `F=16384`, MAD windows around `9000` | Window cap |
| Even and odd pulse widths `1:64` | Spline and endpoints |
| Single impulses at the first and last observed cadence | Circular-shift sign and wrap |
| `w=1` in every band | Reconstruction identity and phase |
| Zero and nearly zero quarters | Degenerate noise estimation |
| Large excursion plus decreasing background noise | Numerical conditioning |
| Bad-band decision margins near zero | Discontinuous classification |
| Spikes at first, middle and last cadence | Haircut edge behaviour |
| Missing minima on one side | A4 compatibility |
| Nonfinite values in each super-resolution phase separately | P2 invalidity policy |

For each fixture, compare intermediate arrays rather than only the final SES:

```text
layout
extended flux
outlier-cleaned extended flux
wavelet coefficients
MAD
whitening coefficients before replacement
bad-band mask
whitening coefficients after replacement
pulse shapes
per-band normalization and correlation
pre-sqrt normalization
interleaved statistics
whitened flux
positive-outlier indices
duration-validity decision
```

A discrepancy in a discrete decision should count as a separate validation failure even if the maximum floating-point error elsewhere is small.

For the eventual GPU implementation, these same fixtures should be run with the production compiler options and reduction algorithms. Agreement of this FFTW-based CPU implementation does not independently establish agreement of a CUDA implementation.

---

# The three issues I would fix first

1. **Fix the `n_cad == F` layout rejection and special pulse handling — P1.**  
   This is a demonstrated reference mismatch with a straightforward regression fixture. It can reject an otherwise usable target outright.

2. **Separate numerical status from NASA's actual duration-validity policy — P2 and P3.**  
   The current interface can turn a numerical discrepancy into a different survey selection decision. Establish exactly which stars and durations are rejected, and why.

3. **Add conditioning and discrete-decision validation before relying on the \(10^{-12}\) claim — N1–N3.**  
   Test low-noise bands, large excursions, extreme weight contrasts, bad-band masks, and haircut masks. These are the cases most likely to escape ordinary randomized tests while producing scientifically consequential differences.

For the NASA-bug list, my highest priorities would be **the noncomplementary sigmoid weights, the inclusion of gap samples in reflection, and the haircut cadence-count mistake**. All three should remain unchanged in the compatibility baseline until their effects have been measured separately.
