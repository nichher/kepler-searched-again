## Review verdict

**I would not start the 10,000-star pilot with this revision.** There is a critical error in the recovery script that systematically converts one category of missed TCEs into recoveries. There are also problems with epoch conversion, the masking boundaries, and the interpretation of results from later passes.

The underlying folding kernels are considerably better than that verdict might suggest. The fixed-point indexing, CPU/GPU agreement on the search space, minimum-event rule, and CUDA reduction structure are generally sound for Kepler-sized inputs. They are not, however, numerically equivalent to NASA's double-precision implementation in all cases.

This is a static review of the supplied listings. I have not executed the code or independently reproduced the reported whole-star comparisons. I distinguish demonstrated defects from questions requiring a missing NASA routine or an experiment.

## 1. Pilot recovery and statistical validity

### F1 — Critical — Misses caused by exhausting the passes are counted as recoveries

**File:** `tools/analysis/pilot_recovery.py:40–49`

```python
elif sum(1 for d in det[k] if d[2] >= a.thr) >= a.passes:
    c = 'passes used up'
...
rec = c.startswith('pass')
```

`'passes used up'.startswith('pass')` is true.

Consequently, every TCE assigned to the `passes used up` category contributes to the recovered numerator, both overall and in every applicable subgroup. The outcomes counter also reports it as recovered.

**Concrete example:** An `ok` star has one DR25 TCE at 100 days and six above-threshold detections at 7, 11, 13, 17, 19 and 23 days. None matches the TCE or its specified harmonics. The script prints `passes used up` under `--list` but reports one recovery out of one.

**Smallest fix:**

```python
rec = bool(hit)
```

Better still, compute recovery independently of the human-readable category and include the status condition discussed next.

Add a regression test with exactly the example above, checking both the summary and the individual listing.

---

### F2 — High — Failed and fallback stars can contribute recoveries

**Files:** `tools/analysis/pilot_recovery.py:38–46`; `tools/kr_search.cu:280–298, 305–324, 372–399`; `FREEZE.md:33–35, 43–44, 54–56`

The Python script tests for a hit **before** checking whether the star succeeded.

The C program makes this reachable: it performs the search and prints detections before determining that the target requires the dropout path. It can also search the remaining durations after an invalid fold input has set `status_ok = 0`.

**Concrete example:** A target exceeds the dropout threshold, but its provisional first-pass detection happens to match a DR25 TCE. If its `tce` line reaches `fold.txt` alongside a fallback status, the script credits a recovery from a search whose results the C program explicitly says are not final.

A process failing on a later pass can produce the same problem if earlier output is retained.

**Smallest fix:** Make unsuccessful status take precedence.

```python
ok = status[k] == 'ok'
hit = [d for d in ds if per_close(d[3], t['P']) and overlap(t, d)]
rec = ok and bool(hit)

if not ok:
    c = 'failed/fallback'
elif rec:
    c = f'pass {min(d[0] for d in hit)}'
...
```

Also skip the fold entirely when a known fallback condition has been established after the duration loop. That saves GPU time and implements `FREEZE.md:43–44`.

The unpacking script was not supplied, so I cannot establish whether provisional lines currently survive unpacking. The analysis script should not depend on their being removed.

---

### F3 — High — The recovery denominator is determined by returned results, not by the frozen sample

**Files:** `tools/analysis/pilot_recovery.py:15–28, 36–38, 52–57`; `FREEZE.md:15–18, 48–56`

The script iterates over `sorted(status)`. It never reads the frozen 10,000-star list.

A missing star therefore disappears from the denominator, rather than being recorded as unprocessed or failed. An extra star can enter the analysis. Duplicate status entries overwrite one another, while duplicate detection entries accumulate.

**Concrete example:** A pod fails before writing status for 100 targets, including ten stars hosting 25 TCEs. The script can report recovery against 1,671 rather than 1,696 TCEs without raising an error.

A retried star with two copies of three above-threshold passes can also be misclassified as having exhausted six passes.

**Smallest fix:** Read the frozen manifest and require:

- Exactly 10,000 distinct expected KICs.
- Exactly one authoritative status per KIC.
- No unexpected KICs.
- At most one authoritative detection per `(KIC, pass)`.
- The expected 860 hosts and 1,696 catalog TCEs for the frozen catalog snapshot.

Either reject an incomplete final analysis or explicitly include missing targets as failures. Freeze a deterministic retry-selection policy before running the pilot.

---

### F4 — High — Rounding the printed MES changes threshold decisions

**Files:** `tools/kr_search.cu:328–334, 372–373`; `tools/analysis/pilot_recovery.py:26–28, 38`; `FREEZE.md:48–51`

The search makes its threshold decision using the in-memory result, but writes MES with only four decimal places. Python reconstructs the decision from that rounded value.

**Concrete example:** An in-memory MES of 7.09998 is below threshold, so the C search stops. It prints `7.1000`, and Python accepts that same terminal, below-threshold result as a detection.

There is a particularly relevant representational example: the nearest binary32 value to decimal 7.1 is approximately `7.099999904632568`. Promoted to double, it is below the double threshold but prints as `7.1000`.

**Smallest fix:** Write a round-trippable MES and an explicit threshold decision.

```c
int detected = pb_mes >= thr;
```

Use `%.17g` for machine-readable floating-point fields and append `detected` to the record. Consume that flag in the frozen analysis.

The period and epoch fields should likewise be written at round-trip precision. Their current rounding errors are much smaller scientifically, but there is no benefit to introducing additional ambiguity at matching boundaries.

---

### F5 — Medium — The proposed recovery test measures agreement at one epoch, not agreement of the transit trains

**Files:** `FREEZE.md:48–53`; `tools/analysis/pilot_recovery.py:29–32, 39`

The implementation uses the catalog period for wrapping the difference between the two supplied epochs. That is a reasonable implementation of the written single-window criterion, but the criterion itself is weak for short periods over a four-year baseline.

**Concrete example:**

- Catalog period: 1.0000 days.
- Search period: 1.0009 days.
- Identical initial epochs.
- Both durations: 1.5 hours.

This passes both conditions. After just 70 orbits the transit centers differ by 1.512 hours, already more than the allowed overlap. After 500 orbits they differ by 10.8 hours.

There is also a representation problem: replacing the detected epoch by an equivalent epoch 500 detected periods later can change the answer without changing its physical ephemeris.

**Smallest fix:** Preserve the proposed metric as the preregistered primary metric if that is the intended definition, but call it **period-and-reference-epoch recovery**. Freeze a second, more physically meaningful transit-train agreement metric before collecting results.

For example, measure the fraction of catalog transit centers within the observing baseline that overlap a predicted detected transit, with a fixed minimum fraction and a stated rule for gaps. A bidirectional match can additionally penalize extra predicted events.

Do not choose that fraction after inspecting pilot recoveries.

---

### F6 — Medium — Several outcome categories and bin boundaries are not fully specified

**Files:** `FREEZE.md:48–56`; `tools/analysis/pilot_recovery.py:29–35, 40–49`

There are several concrete ambiguities:

| Case | Current behavior | Problem |
|---|---|---|
| Catalog MES exactly 20 | Assigned to `>20` | The label is false. |
| Catalog MES below 7.1 | Assigned to `7.1-10` | The label is false if such entries exist. |
| Period difference exactly 0.1% | Strict `<` comparison | “Within 0.1%” does not specify this boundary. |
| Harmonic period with unrelated phase | `harmonic only` | No epoch compatibility is checked. |
| Both a wrong-epoch fundamental and a harmonic | `epoch wrong` | Priority is not frozen. |
| Six unrelated detections | `passes used up` | This proves the cap was reached, not that a seventh pass would recover the TCE. |

**Smallest fix:** State the exact inequalities, catalog MES field, harmonic phase rule, and mutually exclusive category precedence in `FREEZE.md`. Implement those definitions literally.

I would rename `passes used up` to `pass limit reached without match`. Likewise, `not detected` should mean no matching **reported winning detection**, not that the target period never exceeded threshold anywhere on the grid. The current output cannot establish the latter.

For the MES bins, use explicit intervals such as `[7.1,10)`, `[10,20]`, `(20,∞)` and validate the input range.

---

### F7 — Medium — The frozen run configuration is not enforced by the supplied producer or analysis

**Files:** `FREEZE.md:7–18, 26–35, 47–61`; `tools/kr_search.cu:193, 303–308, 394–399`; `tools/analysis/pilot_recovery.py:9–12, 38–44`

The frozen pilot allows six passes. The C program defaults to eight, whereas the analysis defaults to six. The analysis does not exclude passes above `a.passes`.

**Concrete example:** A pod accidentally omits `KR_PASSES=6`. A recovery on pass seven is counted in the supposedly six-pass pilot.

More seriously, `KR_NO_FOLD` sets `maxpass = 0`, but the final status can still be `ok`. Such a run could be interpreted as a successful search with no detections.

The threshold can also be changed independently in the producer and the analysis.

**Smallest fix:** Provide a frozen pilot mode that validates or sets all required parameters, records them in a machine-readable run manifest, and rejects incompatible analysis inputs. Disallow `KR_NO_FOLD` in that mode. Verify pass numbers, ordering, and the below-threshold stopping condition.

For reproducibility, additionally freeze:

- The catalog export, columns and checksum.
- Which result wins on retry.
- The treatment of missing and partial stars.
- The precise cost projection formula, including failed work, startup and idle rental time.

`FREEZE.md:59–61` currently makes the $200 projection a decision criterion without fixing how the projection is computed. There is no minimum recovery criterion for proceeding; that is acceptable if the pilot is descriptive rather than a recovery-based go/no-go decision, but it should say so.

## 2. Folding, numerical equivalence and epochs

### F8 — High — The epoch conversion omits NASA's duration-dependent time origin

**Files:** `tests/octave/pilot/stitch_dump.m:49–51`; `tools/kr_search.cu:334, 349, 353, 380–383`; NASA `compute_multiple_event_statistic.m:158–163, 230–236`

NASA explicitly initializes the search start time differently for odd- and even-cadence pulses:

```matlab
cadence1Timestamp = initialize_search_start_cadence_timestamp( ...
    transitPulseDurationInHours(kPulse), ...
    tpsModuleParameters.cadencesPerHour, ...
    tpsObject.cadenceTimes);
```

The rewrite instead dumps one common timestamp:

```matlab
ct.midTimestamps(1)
```

and uses it for every duration.

**Concrete scenario:** At Kepler's cadence, a 1.5-hour pulse is approximately three long cadences and a 2-hour pulse approximately four. Both searches currently assign the same physical epoch to lag zero. NASA expressly distinguishes the two cases.

This affects not only reported epochs and recovery matching, but also the alignment of masks between different pulse durations.

**What remains uncertain:** The implementation of `initialize_search_start_cadence_timestamp` is not supplied, nor is the subsequent NASA conversion from lag to reported epoch. I would not guess the sign or exact size of the correction. A half-long-cadence difference, if that is what the helper applies, would be approximately 14.7 minutes.

**Smallest fix:** Invoke that NASA helper for each duration in `stitch_dump.m`, dump the resulting time origins, and use the corresponding origin for reporting and cross-duration masking.

For example, if the helper supplies the physical origin of each fold series, the center in trial-duration \(k\)'s super-resolution samples is

\[
c_k=\mathrm{lag}_{\rm det}
 +(t_{0,\rm det}-t_{0,k})\,\mathrm{cpd}\,\mathrm{sr}.
\]

Verify this against NASA with synthetic odd- and even-width transit pulses at known times, including lag zero and a nonzero fractional lag.

This is a missing equivalence step, not a demonstrated sign error.

---

### F9 — Medium — Fixed-point arithmetic does not exactly reproduce NASA's repeated-double position arithmetic

**Files:** `src/kfold.h:3–13`; `src/kfold.c:10–30, 48–53, 86–93`; `src/kfold_cuda.cu:54–70`; NASA `fold_time_series_algorithm.h:182–205`

The header acknowledges a difference in the phase progression, but there is also a difference in the **transit position progression**. NASA accumulates a double period repeatedly. Both ports accumulate a quantized fixed-point period.

Those operations can select different samples.

**Concrete example:** Take `P = 100.7`, lag zero and at least 505 samples.

In ordinary IEEE binary64 repeated addition, the fifth period reaches 503.5. NASA selects index 504.

At 40 fractional bits, the fractional part of `100.7 * 2^40` rounds down. Five fixed-point periods equal

\[
503.5-2^{-40},
\]

so the port selects index 503.

Put a large correlation value at index 504 and zero at 503, with positive normalizations throughout. The MES differs materially, not merely in its last bits.

A separate phase-count example is `P = 1`, step `0.1`: repeated binary64 addition can produce a final lag of `0.9999999999999999`, giving NASA eleven phases, while the fixed-point implementation gives ten.

**Smallest fix:** Keep the fixed-point method if its speed and deterministic behavior are desirable, but describe it as a deliberately different discretization, not exact NASA position equivalence. Add an independent NASA-arithmetic reference implementation and quantify:

- Different phase counts.
- Different sample-index sequences.
- Changed winning lags and periods.
- Threshold crossings.

Run those tests over the actual DR25 grids, not just arbitrary randomized inputs. If exact equivalence is required, the reference path must use NASA's double recurrences.

---

### F10 — Medium — Neither folding port is a double-precision NASA reference; GPU compensation does not preserve winner selection

**Files:** `tools/kr_search.cu:281–286, 315–324, 328–354`; `src/kfold.c:46–53, 87–118`; `src/kfold_cuda.cu:31–37, 65–89`; NASA `fold_periods.c:84–103`; `fold_time_series_algorithm.h:192–199, 222–223, 275–276, 313–321`

NASA receives double correlation and normalization arrays and sums in double. The CPU port already loses precision when constructing `cf` and `nf2`, despite its double accumulators. The GPU additionally rounds its compensated sums, square root, division and comparisons to float.

Kahan compensation reduces error; it does not provide exact sums or preserve the ordering of close candidates.

**Concrete example:** Use period two, step one, six samples, all `norm2 = 1` and:

```text
corr = [5, 5, 5, 5, 5, 5 + 2^-21]
```

All inputs are representable in binary32.

- The CPU's double comparison selects lag one.
- The GPU's last numerator addition rounds `15 + 2^-21` to `15` under nearest-even rounding. Its compensation contains the remainder, but the final MES uses `num.s` alone.
- The GPU sees a tie and selects lag zero.

Both candidates exceed 7.1. On a real star, this kind of change can alter the mask, and therefore every subsequent search pass.

**Smallest fix:** Retain unrounded double fold inputs for a small reference/refinement path. Re-evaluate candidates close to the threshold and close competitors for the maximum using double arithmetic. Ensure the candidate set includes competing phases, not merely the GPU's winning phase.

At a minimum, report measured differences in winner identity and detection decisions against NASA, separately from average or maximum numeric MES error.

The CPU routine is a useful reference for the GPU's fixed-point search, but not an independent exact reference for NASA.

---

### F11 — Low — GPU diagnostic validity differs from NASA even with perfectly exact input cancellation

**Files:** `src/kfold_cuda.cu:13–16, 74–85, 109–110`; `src/kfold.c:94–109`; NASA `fold_time_series_algorithm.h:286–303`

The CUDA comments acknowledge a different validity rule but attribute the difference mainly to float rounding. Exact mathematical cancellation also causes it.

**Concrete example:** One phase, three samples:

```text
corr  = [1, -1, 0]
norm2 = [1,  1, 1]
```

NASA and the CPU classify this phase as invalid for the histogram, mean estimate and valid fraction. The GPU classifies it as valid, with an estimate of \(\sqrt{3}\), and can put it into the zero-MES histogram bin.

This does not change a detectable maximum, and the pilot currently discards those diagnostics. It does matter to the advertised kernel interface and future uses.

**Smallest fix:** Use a separate diagnostic eligibility predicate:

```c
bool diagnostic_valid = valid && mes != 0.0f;
```

Document the remaining precision-dependent differences. If the alternative rule is intentional, document exact cancellation too, rather than suggesting the two definitions differ only through numerical roundoff.

---

### F12 — Medium — Empty period grids produce an out-of-bounds access; grid-cap truncation is silent

**Files:** `tools/kr_search.cu:52–67, 313–334`; NASA `compute_search_periods.m:79–87`

`grid()` can return `np == 0`. The search nevertheless initializes `bi = 0` and later reads `per[bi]`, `lx[bi]` and `mx[bi]`.

**Concrete example:** A 300-long-cadence input, a 15-hour pulse and approximately 49 cadences/day produce a minimum period of 3.90625 days but a baseline-limited maximum around 3.04 days. No periods are generated.

NASA explicitly detects this condition.

There is a second failure mode: `k < cap` silently truncates a grid if the fixed allocation is exhausted. That is unlikely for the stated full-length DR25 configuration, but silently searching only part of an intended grid is inappropriate for a validation run.

**Smallest fix:** Return an explicit grid status. Reject or skip an empty grid according to NASA's calling convention, and fail or grow the allocation if the cap is reached before the grid is complete.

#### Grid equivalence that remains to be established

There are also three configuration-dependent differences I cannot settle from these listings:

- NASA uses `cadencesPerDay` directly (`compute_search_periods.m:58–76`), while C reconstructs it as `24*cph` (`kr_search.cu:54`).
- NASA optionally caps `nTransits` using `maxFoldingsInPeriodSearch` (`compute_search_periods.m:138–144`); C assumes no cap.
- The NASA minimum/maximum-period and phase-lag helper bodies are not supplied.

Dump those parameters and compare the complete period arrays and phase step from Octave for every duration. Check multiple input lengths, especially around transitions to one-cadence period increments. If the actual DR25 parameters make these assumptions exact, no further grid change is needed.

## 3. Multiple-pass search and masking

### F13 — High — The masking bounds remove samples that do not overlap the transit window

**Files:** `tools/kr_search.cu:374–388`; `FREEZE.md:30–32`

The continuous half-width formula is correct for the *nominal* durations:

\[
h=\frac{1.5D+d}{2}\,\mathrm{cph}\,\mathrm{sr}.
\]

The conversion to integer sample bounds is not.

```c
long a = (long)floor(c - half), b = (long)ceil(c + half);
```

The loop is inclusive. These bounds round the interval **outwards**, whereas selecting integer sample centers contained in the interval requires inward rounding.

**Concrete example:** For `c = 100`, `half = 11.47`, the continuous window is `(88.53, 111.47)`.

- Samples overlapping according to the stated center criterion: 89 through 111.
- Samples removed by the code: 88 through 112.

That is two additional super-resolution samples, approximately 19.6 minutes of total extra mask width at Kepler cadence. The error is repeated for every transit and every trial duration.

**Smallest fix:** For strictly positive overlap, use:

```c
long a = (long)floor(c - half) + 1;
long b = (long)ceil(c + half) - 1;
```

If touching endpoints are intended to count, use `ceil` for the lower bound and `floor` for the upper bound instead, and specify that convention in the freeze.

Also resolve the duration-dependent center offset in F8.

The comment at `kr_search.cu:300–302` still says two transit durations, whereas the later implementation and freeze use a 1.5-duration exclusion window. Update that comment.

---

### F14 — High — An unvetted detection can eliminate the search space for subsequent real signals

**Files:** `tools/kr_search.cu:353–388`; `FREEZE.md:30–42`; NASA `compute_multiple_event_statistic.m:218–255`

This is a scientific failure mode of the proposed approximation, not a defect in the arithmetic of zero weighting.

The maximum-MES detection automatically earns the right to erase every predicted transit from every trial duration, regardless of whether its MES is dominated by one event. The printed `max_ses` and `mes_without_max_event` diagnostics do not affect that decision.

**Concrete examples:**

1. Three unit-normalization events with correlations `[15, 0, 0]` give MES \(15/\sqrt{3}=8.66\). The detection meets the three-event rule despite receiving all its positive evidence from one event. Its MES without the largest event is zero.
2. A detection with period 0.5 days and duration 1.5 hours creates, for a 15-hour trial, exclusion intervals of width

   \[
   1.5(1.5)+15=17.25\ {\rm hours}.
   \]

   The centers are only 12 hours apart. The exclusion intervals cover the entire time series. That duration becomes unsearchable on all subsequent passes.

A winning junk signal can therefore hide another planet even when the six-pass limit is nowhere near exhausted.

**Smallest fix consistent with the existing freeze:** Record, per pass and per duration, the fraction of originally usable fold-input samples removed, the number of remaining usable samples, and whether the accepted signal depends on a single event. Flag completely extinguished durations and report these diagnostics in the pilot.

If the goal is to prevent the loss rather than measure it, introduce a prespecified candidate-quality check before allowing a detection to mask the data, with an alternate-candidate search when it fails. That is a scientific change to the frozen algorithm and should be declared as such. I would not invent a veto threshold from the pilot results.

---

### F15 — High — Later passes can create above-threshold detections by selectively removing contradictory events

**Files:** `tools/kr_search.cu:358–388`; `src/kfold.c:48–53, 94–96`; `FREEZE.md:37–42`

Zeroing both numerator and denominator is internally consistent with excluding an event. But applying this exclusion adaptively after maximizing over a very large search space changes which events support other candidate ephemerides.

**Concrete example:** Consider another candidate with four unit-normalization events:

```text
corr = [-4, 4.2, 4.2, 4.2]
```

Before masking:

\[
\mathrm{MES}=\frac{8.6}{2}=4.3.
\]

Suppose the first detected signal's mask removes the negative event but not the three positive events. The candidate then has

\[
\mathrm{MES}=\frac{12.6}{\sqrt{3}}=7.275.
\]

It now passes the threshold and the minimum-event requirement. No new data supported it; the masking removed contradictory evidence.

Because the correlations and normalization estimates themselves still come from the original whitened flux, these detections also do not have the same interpretation as DV's rewhitened searches.

**Smallest fix:** For every later-pass winner, evaluate the identical period, lag and duration against the original, unmasked fold inputs. Report:

- Original MES and event count.
- Current MES and event count.
- Removed positive and negative contributions.
- Fraction of predicted events excluded by previous masks.

The original fold arrays need not all be duplicated if a compact mask is maintained separately and applied when constructing the GPU input.

Use the diagnostics to distinguish mask-dependent detections in the pilot. Whether to reject them requires a separately justified rule; real planets can also benefit from removing overlapping signals.

---

### Verified correct — Search passes

**Files:** `tools/kr_search.cu:280–298, 308–311, 357–389`; `src/kfold.c:154–172`

Subject to the epoch and endpoint issues above:

- **Verified correct:** The mask is calculated separately for each trial duration, in super-resolution sample units.
- **Verified correct:** Both correlation and squared normalization are cleared, preserving the zero-weight invariant and preventing excluded events from satisfying the minimum count.
- **Verified correct:** The backwards extension at lines 381–382 includes a predicted transit before the first nonnegative lag when its window reaches the data. Simply starting at `pb_lag` would have missed this.
- **Verified correct:** The forward loop extends beyond the last in-range transit center far enough to handle the last partial window, then clips array accesses.
- **Verified correct:** The event-count diagnostic counts positive-normalization events, not merely predicted transit positions.
- **Verified correct:** For a positive detection, the leave-largest-SES-out calculation removes both that event's correlation and its normalization contribution.
- **Verified correct:** The search stops below threshold and does not mask after the last permitted pass. It deliberately emits a terminal below-threshold result; F4 addresses how the consumer distinguishes it.
- **Verified correct:** A previously zero-weighted sample remains zero on subsequent passes.

The mask also extends over predicted transits whose detected-duration event was already excluded by de-emphasis. That is consistent with masking the entire predicted ephemeris, rather than only observed events, but this distinction is worth stating explicitly in `FREEZE.md`.

## 4. GPU implementation, limits and performance

### F16 — Medium — A highly contended shared-memory atomic is performed for every valid phase even when no histogram is requested

**Files:** `src/kfold_cuda.cu:46–60, 78–85, 91–110`; `tools/kr_search.cu:324`

The production search always passes `NULL, NULL` for the histogram. Consequently, `n_bins == 0`.

Nevertheless:

```c
atomicAdd(&s_hist_n, 1ull);
```

runs for every valid phase. All threads in the block contend for the same 64-bit shared-memory location. The resulting count is subsequently added to a global histogram total that the caller does not use.

Moreover, `s_valid[0]` already contains the same count after reduction under the current validity rule.

**Concrete scenario:** Every ordinary production fold, particularly periods with tens of thousands of phases. This is unnecessary work proportional to the number of valid phases, not merely to the number of periods.

**Smallest fix:** Remove `s_hist_n` and use the reduced count:

```c
if (t == 0 && n_bins > 0 && s_valid[0])
    atomicAdd(hist_total, (unsigned long long)s_valid[0]);
```

If histogram and diagnostic eligibility are later separated, maintain the histogram count in a thread-local accumulator and reduce it only in histogram-enabled kernels.

I would benchmark this change first. It is a clear source-level inefficiency; its actual speedup must be measured.

---

### F17 — Medium — The production path computes and transfers unused diagnostics on every pass

**Files:** `src/kfold_cuda.cu:46–50, 78–110, 141–166`; `tools/kr_search.cu:313–326, 328–355`

The search allocates and retrieves:

- Maximum MES and lag.
- Minimum MES and lag.
- Mean MES estimate.
- Valid-phase fraction.

It never consumes the minimum lag, mean estimate or valid fraction. Minimum MES is only used for the first-pass `fold` diagnostic.

All six outputs are nonetheless allocated, computed, copied to staging buffers and copied again to caller buffers, even when the API's corresponding output pointers are null.

At 1.8 million periods per star and pass, the six result arrays alone amount to approximately 57.6 MB of device-to-host transfer, before input transfers and allocation overhead.

The kernel also reserves the histogram's 8 KiB shared array even when histogram accumulation is disabled. Its other shared reduction arrays bring the static allocation to approximately 19 KiB per block.

**Smallest fix:** Add a specialized production kernel, preferably using compile-time flags:

- No histogram.
- No mean or valid-fraction reduction.
- Maximum MES and lag only on later passes.
- Optional minimum MES on the first pass.

Allocate only requested arrays and reuse a workspace across durations and passes. Cache the period grids and fixed-point periods across passes rather than rebuilding them at lines 314–316.

A subsequent optimization would be a warp-level reduction followed by a small block reduction. Profile before replacing the current simple, deterministic reduction.

---

### F18 — Medium — GPU slot acquisition can hang indefinitely on a configuration error

**File:** `tools/kr_search.cu:167–187`

All `open` failures and `flock` failures are interpreted as occupied slots.

**Concrete example:** Set `KR_GPU_LOCK_DIR` to a nonexistent directory or a directory not writable by the worker. Every `open` fails. The program sleeps and retries forever while the rented pod continues accruing charges.

**Smallest fix:** Fail immediately for permanent errors. Retry only lock contention and well-defined transient failures.

```c
if (fd < 0) {
    perror(p);
    exit(2);
}
```

For `flock`, distinguish `EWOULDBLOCK`/`EAGAIN` from genuine errors. Add a configurable acquisition timeout and include the lock directory and device in diagnostics.

Also verify that workers sharing a GPU actually share the same lock-file namespace. Separate containers with private lock directories do not coordinate merely because the environment variable strings match.

---

### F19 — Low — Published input bounds do not prevent all integer overflow cases

**Files:** `src/kfold.h:25–29, 41–42`; `src/kfold.c:20–30, 46–53`; `src/kfold_cuda.cu:56, 67–72`

There are two distinct generic-library boundary problems. Neither is reachable with DR25 periods.

1. Both `period` and `step` may equal `KF_MAX_PERIOD`, which is \(2^{62}\). The expression

   ```c
   period + step - 1
   ```

   overflows signed 64-bit arithmetic in the intermediate addition.

2. The API accepts arbitrarily small positive fixed-point periods. The number of sampled positions can then exceed the capacity of `int32_t ns`.

   For example, with a period of \(1/1024\) sample and \(2^{21}+1\) samples, lag zero has \(2^{31}+1\) positions. With positive normalizations, the event counter overflows.

**Smallest fix:**

```c
1 + (period - 1) / step
```

for positive operands, and use a 64-bit event counter or saturate at `min_ses` where only the threshold comparison is needed. Alternatively, impose and document a physically meaningful minimum period of one sample.

---

### F20 — Low — CPU allocation-failure handling violates its documented output contract

**Files:** `src/kfold.h:44–50`; `src/kfold.c:69–84, 113–131`

The header promises untouched outputs on allocation failure. If a thread's local histogram allocation fails, that thread sets `alloc_fail` but the parallel loop continues and writes per-period outputs. The function eventually returns `-1`.

**Concrete scenario:** A histogram-enabled OpenMP call under memory pressure succeeds in allocating the global histogram but fails to allocate one worker's private histogram.

**Smallest fix:** Synchronize after thread-local allocation and skip all output-producing work if any allocation failed. Alternatively, weaken the documented contract explicitly.

This does not affect the pilot's histogram-disabled path.

---

### Verified correct — GPU concurrency, memory and ordinary integer ranges

**Files:** `src/kfold_cuda.cu:34–111, 120–184`; `src/kfold.h:22–31`

- **Verified correct:** One block owns each period's result slots. I found no inter-block race on those outputs.
- **Verified correct:** Shared reduction initialization and each reduction stage are separated by unconditional block barriers. The source and destination ranges within each stage are disjoint.
- **Verified correct:** Shared histogram updates and cross-block histogram aggregation use atomics.
- **Verified correct:** The reduction's smaller-lag tie-break matches the CPU's first-in-order rule for genuinely equal, finite MES values.
- **Verified correct:** For Kepler-sized inputs, position addition, the half-sample offset, phase multiplication and sample-index conversion are comfortably within their integer ranges.
- **Verified correct:** A 256-thread block and the stated period counts are within the ordinary grid and block dimensions of modern CUDA devices. There is no 65,535-block limitation on the relevant grid-x dimension on these devices.
- **Verified correct:** CUDA allocation, transfer, event and launch failures are checked. Synchronizing the end event also checks for asynchronous execution failure. Staging protects caller result arrays from partially completed transfers.
- **Verified correct:** The GPU processes one duration at a time; it does not hold all 14 full period grids simultaneously.

The explicit device allocation per call is approximately

\[
8n_{\rm sr}+40n_{\rm periods}+8\max(n_{\rm bins},1)+8
\]

bytes, excluding CUDA context and runtime overhead. At the hard grid cap and a full Kepler input, this is about 82 MiB per process. The typical per-duration allocation should be substantially smaller.

**Multi-process qualification:** The slot mechanism limits concurrent holders, but `cudaFree` does not destroy a CUDA context. The lock is released at `kr_search.cu:391`, shortly before process exit, rather than after confirmed context destruction. I would measure actual peak device memory with the intended process count and pod image instead of assuming the explicit arrays dominate memory consumption. The supplied code alone does not demonstrate a persistent GPU memory leak.

The one-block-per-period design provides ample grid-level parallelism. Its balance between short-period serial accumulation and long-period phase parallelism should be measured with a profiler; I would not redesign it before removing F16 and F17.

## 5. NASA and Octave semantics: checked and unresolved

### Verified correct — Core fold semantics

**Files:** `src/kfold.c:33–55, 85–119, 134–172`; NASA `fold_time_series_algorithm.h:182–205, 222–245, 273–325`

For a common set of representable positions and common input values:

- **Verified correct:** Nonnegative sample positions use round-half-up, rather than ties-to-even.
- **Verified correct:** The last transit is selected using the continuous position condition `c <= n-1`, not by testing whether the rounded index fits. This distinction matters near the end of the series.
- **Verified correct:** The lag range is zero through strictly less than the period.
- **Verified correct:** The exact fixed-point ceiling count and `i * step` agree between the CPU and GPU outside the generic overflow edge in F19.
- **Verified correct:** NASA's `corr != 0 || normSquared != 0` is equivalent to `norm2 > 0` under the invariant enforced by `kf_check_inputs`.
- **Verified correct:** The three-event requirement counts a positive-normalization event even when its individual correlation is zero.
- **Verified correct:** The CPU computes the ratio of the correlation sum to the square root of the squared-normalization sum, not a sum or mean of SES values.
- **Verified correct:** The CPU's strict extrema comparisons preserve the earliest lag on equal values.
- **Verified correct:** CPU histogram truncation and normalization over nonzero-MES phases mirror the supplied NASA implementation for ordinary finite values. The empty-histogram difference is explicitly documented.

The NASA pulse loop is descending and uses a strict improvement test (`compute_multiple_event_statistic.m:130–131, 249–255`). The rewrite uses the order of the dumped duration array and strict improvement (`kr_search.cu:311, 351–354`). If that array is ascending, equal maxima across durations select different widths. This is separate from the verified within-period tie rule. An equal-MES synthetic two-duration test would establish the effect; if NASA's priority is desired, iterate in descending duration order or implement the priority explicitly.

### Verified correct — Grid recurrence where the same inputs are supplied

**Files:** `tools/kr_search.cu:54–65`; NASA `compute_search_periods.m:70–77, 94, 127–155`

The super-resolution scaling, `4*(1-rho)*duration`, ceiling transit count in the uncapped case, maximum one-sample period increment, fractional-to-integer transition, and inclusive maximum-period loop match the supplied NASA recurrence. This is conditional on the unresolved parameter and helper checks beneath F12.

### Verified correct — Catalog time conversion and basic matching arithmetic

**File:** `tools/analysis/pilot_recovery.py:14–18, 29–32`

The numeric conversion is correct:

\[
\mathrm{BKJD}+2454833.0-2400000.5
=\mathrm{BKJD}+54832.5.
\]

The modulo expression correctly returns the nearest signed epoch separation modulo the catalog period, and multiplying by 24 correctly compares days to durations in hours. The strict overlap inequality matches the word “under” in the freeze.

This verifies the arithmetic, not that both sources supply the same physical timescale. Confirm that `ct.midTimestamps` is in the barycentric time convention compatible with the catalog's BKJD, rather than treating the subtraction of a Julian-date offset as a time-scale transformation.

### Octave versus MATLAB — Targeted tests still needed

The following are not established bugs from the supplied evidence. They are specific missing equivalence tests.

| Location | Question | Test that settles it |
|---|---|---|
| `tests/octave/gate3b/shims/local_max.m:1–9` | Does the unavailable NASA routine select the first plateau sample, exclude endpoints and handle NaNs this way? | Compare isolated peaks, `[0 2 2 0]`, `[2 1 0]`, `[0 1 2]`, short vectors and vectors adjacent to NaNs against a NASA installation or archived intermediate results. |
| `tests/octave/pilot/stitch_dump.m:31–45`; NASA `compute_multiple_event_statistic.m:209–215` | Can positive-outlier indices or the detrended haircut flux differ by duration? | Run untruncated NASA `compute_cdpp_time_series` and compare every duration's flux and positive-outlier indices, including a star with several large positive excursions. |
| `tools/kr_search.cu:76–98, 114–127, 165, 281–286`; NASA `fold_statistics_at_trial_periods.m:94–101` | Are fractional de-emphasis weights applied exactly as NASA applies them, especially to normalization? | Feed weights `0`, `0.25`, `0.5`, `1` into the actual NASA helper and compare both output series before and after squaring. Include isolated, adjacent and boundary discontinuities with row and column index vectors. |
| `tools/kr_search.cu:76–98` | Does the reconstructed colon range agree with both Octave and MATLAB at ramp endpoints? | Compare all ramp elements in hexadecimal floating-point representation for the actual tweak and safe-mode ramp lengths. |
| `tests/octave/pilot/stitch_dump.m:19–23, 25–40` | Are the expected shims and random streams used under the actual pod environment? | Record `which` results for relevant functions and repeat the same star in fresh processes, then in different star orders, comparing the dumped arrays byte-for-byte. |

In particular, the comment in NASA's `fold_statistics_at_trial_periods.m:94–97` is not sufficient evidence that `kr_search.cu:285` is wrong to leave nonzero normalizations unchanged. The actual `apply_deemphasis_weights` body is required to settle that question.

`local_max.m` correctly implements its **stated assumed semantics**. Agreement with the missing NASA routine is inherently unverified. Comparing the rewrite to NASA-under-Octave with the same stand-in cannot establish MATLAB DR25 equivalence for that step.

## The three issues I would fix first

1. **The recovery accounting, beginning with F1.** Fix `startswith('pass')`, enforce successful status, preserve threshold decisions and validate the frozen sample denominator. The current script can report scientifically incorrect recovery fractions even with perfect search outputs.

2. **The physical time and masking geometry, F8 and F13.** Obtain NASA's per-duration time origins, apply them both to reported epochs and cross-duration masks, and correct the outward-rounded mask endpoints. These errors affect the actual detections produced on later passes.

3. **The interpretation and auditability of later-pass detections, F14 and F15.** Retain the original fold inputs or equivalent mask history, report unmasked statistics for later winners, and measure how much search space each accepted candidate destroys. Freeze those diagnostics and their interpretation before seeing pilot results. Without them, the pilot cannot distinguish failure to find a signal from suppression by a previous junk detection, or an independently supported recovery from one that depends on adaptive masking.
