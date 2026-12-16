## Review summary

**I would not sign off on this revision for the 200,000-star production run yet.** The main concerns are silent acceptance of incomplete searches, stale fold inputs after failed rewhitening, insufficient validation of the stitch dump, and GPU-slot bookkeeping.

I found no obvious systematic one-cadence error in the main search, nor an integer-size problem at ordinary Kepler dimensions. The basic multiple-pass masking design is sound.

This is a static review of the three supplied listings. I have not executed the program. Where correctness depends on the implementation of `whiten.c`, `kfold*`, or NASA's MATLAB files rather than their supplied interfaces, I identify the test that would settle it.

All findings below refer to **`tools/kr_search.cu`** unless otherwise indicated.

---

## High severity

### 1. Failed rewhitening leaves stale durations eligible to win the next pass

**Lines 737–757, particularly 745–751.**

When either whitening operation fails:

```c
if (wh_whitening_coefficients(&st, vw, w) || wh_hires(&st, w, width, ch, nh)) {
    nbad++;
    continue;
}
```

the corresponding `cfs[k]` and `nfs[k]` are neither replaced nor invalidated. They still contain the previous pass's whitening results.

The subsequent masking loop applies the cumulative masks to those stale arrays, and the next search compares them against successfully rewhitened durations.

**Scenario:** With `KR_REWHITEN=1`, a strong planet is removed after pass 1. Rewhitening the 12-hour duration fails, but the other 13 durations succeed. The 12-hour duration can still win pass 2 using its old noise estimate. Even if every duration fails, the final status can be `ok`.

The diagnostic `failed_durations` does not prevent this.

**Smallest fix:** Fail the star on an unsuccessful rewhitening operation. If scientific invalidity is intentionally recoverable, exclude that duration by freeing and nulling its arrays, distinguish it from an operational error, and report the exclusion in the final status.

---

### 2. Rewhitened fold inputs bypass the validation performed on first-pass inputs

**Lines 499–503, 521–523 versus 748–752.**

The initial fold inputs go through `kf_check_inputs`. Regenerated inputs do not.

A finite double-precision normalization can overflow when squared and converted to `float`, or underflow to zero while its correlation remains nonzero. Successful `wh_hires` therefore does not establish that the resulting float arrays satisfy the kfold contract.

**Scenario:** A replacement produces an exceptionally small local noise estimate. `nh[i] = 1e20` is finite, but its squared value exceeds `FLT_MAX`. The second pass receives an infinite normalization even though the same condition in the first pass would produce `fold-input`.

The search can subsequently report `ok`.

**Smallest fix:** Run `kf_check_inputs` after rebuilding each duration and before folding it. Preferably factor both initial and subsequent double-to-float conversions and validation into one helper.

Also verify that the implementation checks finite correlations independently of the normalization; the contract in `src/kfold.h:37–39` does not explicitly guarantee that.

---

### 3. An operational failure in `wh_hires` is treated as ordinary scientific invalidity

**Lines 478, 497, 517; interface `src/whiten.h:23–24, 90–98`.**

The whitening interface distinguishes:

- `0`: success;
- `1`: nonfinite scientific result;
- `-1`: bad input or failure.

The driver treats every nonzero `wh_hires` result as an invalid duration:

```c
if (bad) {
    n_invalid++;
    printf("fold %ld %.2f invalid\n", kic, dur);
    continue;
}
```

**Scenario:** Force `wh_hires` to return `-1` for one duration while the other 13 succeed. The star receives an ordinary `ok` result with one invalid duration, concealing an implementation/input failure as a property of the star.

The injection path at line 517 similarly discards every nonzero return without distinguishing the cause.

**Smallest fix:**

```c
if (bad < 0) {
    fprintf(stderr, "%ld %.2f: hires statistics failed\n", kic, dur);
    return 1;
}
if (bad > 0) {
    /* existing scientific-invalid-duration handling */
}
```

Apply the same distinction to injected signals and rewhitening.

---

### 4. A star can receive `ok` without searching a single period

**Lines 601–606, 648–658, 707, 766–772.**

`n_valid` counts valid whitening/fold-input arrays, not durations actually folded. There is no final check that a search took place.

Two independent ways to reproduce this:

- `KR_PASSES=garbage`: `atoi` returns zero, the search loop never executes.
- `KR_DURATIONS=15 KR_MAX_PERIOD=1`: the duty-cycle lower bound is approximately 3.90625 days, so the duration has no permissible periods.

Provided the whitening succeeds and no dropout is flagged, either can produce:

```text
best <kic> 0.00 -1.0000 0.00000000 0.000000
star <kic> ok ...
```

The second case is particularly relevant to unattended USP searches with custom grids.

**Smallest fix:** Strictly validate `KR_PASSES` as a positive bounded integer when folding is enabled. Separately count successfully folded first-pass durations and return a nonfinal status such as `no-search-periods` when that count is zero.

Preserve the intentional `KR_NO_FOLD` status separately.

---

### 5. Missing or malformed metadata can silently corrupt scientific results

**Lines 396–419, 461–462, 528–530, 766–767.**

The metadata parser ignores every `sscanf` return value. The only numerical checks at line 419 are:

```c
sr != 3 || !ncad || !cph
```

In particular, `cpd`, `t0`, and `kic` are not required, and `!cph` does not reject NaN, infinity, or negative values.

**Concrete failures:**

- Delete `t0mjd` from an otherwise valid dump. `t0` remains zero. Odd-width durations acquire completely wrong absolute epochs. If `t0start_mjd` is present, even-width durations retain real MJD origins, breaking cross-duration masking as well.
- Change `dropout_thr` to `nan`. Both comparisons at line 767 become false, disabling the dropout fallback.
- Supply `t0start_mjd inf`. A cross-origin mask can enter the subtraction loop at line 211 with positive infinity and never progress.

**Smallest fix:** Track successful parsing of required fields and validate their domains before loading or processing data. At minimum:

- positive, bounded `ncad`;
- positive finite `cph`, `cpd`;
- present, finite `t0mjd`;
- finite `t0start_mjd` if supplied;
- valid `kic`, `minses`, `rho`, ramp lengths and thresholds.

Keep the deliberate fallback for **absent** `t0start_mjd`, not malformed values.

---

### 6. Unchecked discontinuity indices write outside the allocated array

**Lines 119–132, 148–157, 415, 427, 461.**

Unlike the gap/fill indices at line 146, discontinuity indices are converted to integers and passed directly into `set_deemphasis_parameter`.

That function executes:

```c
for (int i = a; i <= b; i++) out[i - 1] = 0;
```

**Scenario:** A dump with `discidx.f64 = [0]` writes `out[-1]`. A dump with a single discontinuity at `ncad+1` writes `out[ncad]`. Both are outside the allocation. A NaN or sufficiently large value also makes the floating-to-integer conversion invalid.

This is more serious than simply giving a cadence the wrong weight: it can corrupt the process or produce an apparently successful numerical result.

**Smallest fix:** Before conversion, require every discontinuity index to be finite, integral and in `[1,n]`. Validate `disc_shape` against the number of stored elements, and reject malformed shapes rather than relying on the column-count heuristic alone.

Apply equivalent validation to the other cadence-index vectors instead of silently ignoring out-of-range entries.

---

### 7. Injection rows can be associated with the wrong signal or the wrong star

**Lines 332–356, 456, 616–628.**

The injection reader parses `k` but never checks it against the current star's KIC. It also uses the count of accepted rows, `m`, to choose `.sig<m>.f64`.

**Scenario A:** A worker accidentally supplies another star's injection table. If the cadence counts match, the signal can be accepted and processed using the current star's coefficients. The output is labelled with the current star's KIC.

**Scenario B:** Injection row 0 has a malformed period, while row 1 is valid. Row 0 is silently skipped, and row 1 attempts to load `.sig0.f64`. An expected MES can then describe a different injected signal from the period and epoch printed beside it.

Additionally, an explicitly requested but unreadable injection table returns zero injections at line 334 and permits an ordinary `ok` result.

**Smallest fix:** Pass the expected KIC into `read_injections`, validate it, and fail on malformed injection records rather than renumbering them. Require finite positive periods and durations. Distinguish failure to open the requested table from an intentionally missing individual signal file, for which the documented `E = nan` behavior is reasonable.

This matters especially because the expected MES is being used as a completeness label.

---

## Medium severity

### 8. Period used for masking is not necessarily the period actually folded

**Lines 209–216, 661, 680, 702–703, 736, 759; `src/kfold.h:3–13, 22–24`.**

The kernel searches the quantized fixed-point period `pq[bi]`, but the masking code uses the original floating-point period:

```c
pb_pc = per[bi];
pb_lag = kf_from_q(lx[bi]);
```

The lag and period therefore come from different numerical representations. The mask then advances its centers through repeated floating-point addition.

Usually the difference is negligible. It is not negligible for a **strict integer sample-boundary comparison**.

**Concrete boundary case:** Use `cph=2`, `cpd=48`, `sr=3`, detection and trial duration both 2 hours, and lag zero. With the default duty limit, the minimum period is mathematically 75 super-resolution samples. The floating-point grid expression can produce `74.99999999999999`, while its Q40 representation is exactly 75.

The mask half-width is exactly 15 samples. At the second transit:

- folded center 75: sample 60 lies exactly on the boundary and must be retained;
- raw center just below 75: sample 60 is masked.

This can change the next pass.

**Smallest fix:** Store `pb_pc = kf_from_q(pb_pq)` and generate centers from the original lag and integer transit number rather than an accumulated `c += pc`. For exact boundary consistency, use the same fixed-point center progression as kfold and convert only for the duration-origin offset and mask comparison.

The same consistency improvement applies to `remove_transits`, which currently reconstructs the detection position through an absolute MJD round trip.

---

### 9. `kf_find_ses` errors are silently converted into plausible TCE diagnostics

**Lines 715–724; `src/kfold.h:69–76`.**

The function explicitly returns `-1` on invalid parameters or insufficient capacity. Neither call checks for that result.

A negative return causes the following loops to execute zero iterations. The preinitialized accumulators then produce ordinary-looking zero event counts, zero SES and zero MES.

There is also a relevant sentinel in the fold interface: `src/kfold.h:45–50` permits lag `-1` when there is no winning phase.

**Scenario:** Make the winning fold entry have MES zero and lag `-1`, as can occur if no usable phase exists, or inject a `kf_find_ses` failure in a test build. The driver emits a fabricated diagnostic instead of recognizing the absent phase or operation failure.

**Smallest fix:** Check for an absent winning lag before constructing a TCE. Check both `ne < 0` and `ne0 < 0`, treating operational errors as failures. Handle a genuine no-phase result explicitly rather than passing its sentinel to the single-phase routine.

---

### 10. Quarter-boundary transits are only partially removed during rewhitening

**Lines 230–259.**

`remove_transits` chooses one quarter from the midpoint of the entire replacement interval:

```c
int q = lab[(a + b) / 2];
```

It then replaces only cadences carrying that label.

**Scenario:** A transit interval covers indices 46–53, with quarter A ending at 49 and quarter B starting at 50. The selected quarter is A. Cadences 46–49 are replaced; cadences 50–53 retain the planet.

A midpoint carrying the missing-quarter label `-1` can similarly prevent removal of the observed part of an event.

This contradicts the stated purpose of removing the previous detection from the whitening noise estimate.

**Smallest fix:** Split each replacement interval into contiguous observed-quarter segments and perform the same-quarter interpolation separately for each segment. Skip `-1` segments explicitly.

This only affects `KR_REWHITEN=1`.

---

### 11. GPU context lifetime can exceed slot lifetime

**Lines 265–270, 604, 665–671, 763–772.**

The lock is released before final output and process termination:

```c
if (gpu_fd >= 0) close(gpu_fd);
```

Closing a lock descriptor does not release a CUDA context. Unless the CUDA folding implementation explicitly destroys its context, it ordinarily remains alive until process termination.

**Scenario:** Two slots are configured. A process finishes folding, releases its slot, then blocks writing its final output to a stalled pipe or filesystem. Another process acquires the slot and initializes CUDA. Three contexts can now be alive despite the intended two-context limit.

With approximately 90 workers, this is worth avoiding even when the overlap is normally brief.

**Smallest fix:** Explicitly release CUDA resources and the context before closing the slot, or retain the descriptor until process termination rather than releasing it before potentially blocking output.

**Test to settle the implementation-dependent part:** With `KR_GPU_SLOTS=1`, block a worker after line 763 and inspect the GPU process/context list while another worker enters folding. If the fold library already tears down the context, this issue does not materialize.

---

### 12. GPU slot count parsing permits overflow and an infinite wait

**Lines 310–325.**

Unlike `KR_NGPUS`, `KR_GPU_SLOTS` uses unvalidated `atoi`, and its multiplication by the GPU count is unchecked:

```c
if (ng > 1) n *= ng;
```

**Scenario:** `KR_GPU_SLOTS=1073741824 KR_NGPUS=2` overflows a signed 32-bit `int`. On a typical wrapping build, `n` becomes negative, the inner loop never runs, and the outer loop sleeps forever without attempting a single lock.

More ordinary mistakes such as `KR_GPU_SLOTS=two` silently become one slot.

**Smallest fix:** Use the same checked `strtol` approach as `kr_ngpus`, impose a practical upper bound, and check `slots <= INT_MAX/ng` before multiplication.

---

### 13. Multi-GPU device selection is not fully validated

**Lines 278–291, 309, 321.**

The existing visibility list is only checked far enough to select the current slot. The code also ignores `setenv` failure and silently truncates long device identifiers.

There is a specific distinction between an unset and an explicitly empty `CUDA_VISIBLE_DEVICES`: an empty value normally means no GPU is visible. This implementation treats it as unset when `KR_NGPUS>1`.

**Scenarios:**

- `KR_NGPUS=2 CUDA_VISIBLE_DEVICES=0`: workers receiving even slots run, while workers receiving odd slots fail. A machine-wide configuration error becomes intermittent per-star failure.
- `KR_NGPUS=2 CUDA_VISIBLE_DEVICES=""`: the driver overwrites an explicit no-GPU setting.
- Workers sharing the same lock directory but using visibility lists `0,1` and `1,0` can map distinct slots to the same physical GPU, violating the intended per-device limit.

**Smallest fix:** Validate the entire visibility configuration before competing for a slot, reject empty or duplicate entries, check `setenv`, and require a consistent ordered device list across workers sharing a lock directory.

For a more robust implementation, leave the visibility list unchanged and select the corresponding visible ordinal with a checked `cudaSetDevice` before the first operation that establishes a CUDA context.

**Binding test:** Run with `KR_GPU_SLOTS=1 KR_NGPUS=2 CUDA_VISIBLE_DEVICES=1,0`, hold both processes in folding concurrently, and verify their actual device UUIDs against their acquired slot numbers. The supplied code alone cannot establish whether another CUDA initialization path has already consumed the visibility setting.

---

### 14. The CPU build acquires GPU slots and modifies CUDA visibility

**Lines 294–326, 602–605, 665–671, 763.**

`gpu_slot_acquire` is called regardless of `FOLD_CPU`. The conditional compilation only surrounds the actual folding function.

**Scenario:** A CPU validation job runs alongside the production GPU jobs. It can occupy a GPU slot for the entire CPU fold, preventing a GPU worker from running. Alternatively, a CPU-only job can fail because its GPU lock directory is absent or `KR_NGPUS` is malformed.

This is an unintended behavioral difference from a genuinely independent CPU reference build.

**Smallest fix:**

```c
int gpu_fd = -1;
#ifndef FOLD_CPU
if (!no_fold)
    gpu_fd = gpu_slot_acquire(&gpu_wait);
#endif
```

Guard other GPU-only configuration handling similarly.

---

### 15. Duration and other search configuration parsing silently changes the requested search

**Lines 79–85, 432–442, 601–605, 638, 668.**

The duration parser uses `atof` and terminates at 64 entries without checking whether more entries remain.

**Scenarios:**

- `KR_DURATIONS=1.5,2.5oops,3` accepts `2.5oops`.
- A 65-entry duration list silently drops the last duration.
- `KR_MIN_PERIOD=0.1days` is accepted as `0.1`.
- `KR_PEAK_MIN=nan` makes `mx[b] < peak_min` false for every finite maximum, disabling the requested peak cutoff.
- `KR_REWHITEN=yes` silently disables rewhitening because `atoi("yes")` is zero.

These are configuration reproducibility problems, not merely cosmetic diagnostics.

**Smallest fix:** Add shared strict numerical parsing helpers using `strtod`/`strtol`, full-consumption checks, finite checks and parameter-specific ranges. Reject excess duration entries rather than truncating them. Check `strdup` failure as well.

The command-line threshold parser at lines 382–390 is a good model.

---

### 16. Binary input files with incomplete trailing doubles are accepted

**Lines 57–67.**

`read_f64` computes:

```c
*n = b / 8;
```

without checking `fseek`, `ftell`, or whether the file length is divisible by eight.

**Scenario:** A 14-duration file is truncated from 112 bytes to 111 bytes. The reader accepts 13 doubles and ignores the other seven bytes. Unlike the fixed-length flux arrays, the duration vector has no subsequent expected-length check. The star can receive `ok` after silently losing a trial duration.

A truncated gap-index vector can similarly omit a cadence that should have been de-emphasized.

**Smallest fix:** Require successful seeking, nonnegative `ftell`, and `b % sizeof(double) == 0` before allocating or reading. Validate that the duration vector is nonempty and contains finite, supported values.

Also reject truncated paths by checking the return value of `snprintf`.

---

### 17. Fold dumps and primary output do not reliably report write failures

**Lines 504–509, 768–772.**

The optional fold-dump path ignores `mkdir` and `fopen` failures and passes the resulting file pointer directly to `fwrite`.

**Scenario:** `KR_DUMP_FOLD` names an unwritable directory. `fopen` returns `NULL` and the driver invokes undefined behavior. With a full filesystem, `fwrite` or `fclose` can instead fail and leave a truncated validation dump without any error being reported.

The main output has a related issue: buffered `printf` output is never checked. Redirecting stdout to `/dev/full` can result in exit status zero even though the result was not successfully written.

**Smallest fix:** Check directory creation, path construction, open, write and close operations for the dump. Before returning success, check:

```c
if (fflush(stdout) == EOF || ferror(stdout)) {
    perror("kr_search: result output");
    return 1;
}
```

This matters for a batch system that uses exit status to record successful stars.

---

## Low severity

### 18. SES suppression can swallow a separate event despite a deep intervening valley

**Lines 531–538, 552, 575–591.**

The mandatory half-width suppression bypasses the valley test. Once traversal passes that mandatory region, a sample above half the peak is accepted immediately, even if a deep valley occurred inside the mandatory region.

**Scenario:** Let `w=9`, `hw=4`, with these SES values relative to the strongest peak:

| Offset | 0 | 1 | 2 | 3 | 4 | 5 |
|---:|---:|---:|---:|---:|---:|---:|
| SES | 10 | 4 | 0 | 6 | 7 | 8 |

The second peak is outside the mandatory exclusion radius and separated by a valley below one quarter of the first peak. Nevertheless, the loop advances unconditionally through offset 4, then accepts offset 5 because it is above half the first peak. Both peaks are suppressed together.

**Smallest fix:** Track whether a deep valley was crossed inside the mandatory exclusion radius. Always suppress that radius, but do not extend suppression into the next above-half-height lobe if such a valley separates it from the original peak.

This affects the optional `ses` catalog, not the main fold.

---

### 19. MES without the strongest event suffers avoidable subtractive cancellation

**Lines 714–721.**

The calculation subtracts the strongest event's normalization from the accumulated normalization:

```c
double mes_wo = den - nmax > 0
    ? (num - cmax) / sqrt(den - nmax) : 0;
```

**Scenario:** Three events have normalization-squared values `2^60, 1, 1` and correlations `2^34, 1, 1`. These are all representable as float inputs. In double precision, adding the two small normalizations to `2^60` loses them. Subtracting `nmax` then gives zero instead of two.

The reported MES without the strongest event is zero instead of `sqrt(2)`.

**Smallest fix:** Record the index of the strongest event, then accumulate numerator and denominator again while skipping that event. The additional work is negligible relative to folding.

This is primarily a robustness improvement for extreme dynamic ranges.

---

## Questions requiring a targeted test

I would not count the following as confirmed defects from the supplied material.

### A. Partial de-emphasis of normalization

**Lines 200, 464, 499–503, 748–751.**

Correlation is multiplied by `wv`, but normalization squared is unchanged except when the weight is exactly zero.

That may be precisely the intended NASA behavior: attenuating the correlation without proportionally attenuating the denominator is a way of suppressing SES near discontinuities.

It should **not** be changed merely because the expressions look asymmetric.

**Settling test:** Feed NASA's `apply_deemphasis_weights` known correlation and normalization vectors with parameters `p = [0, 0.25, 0.5, 0.75, 1]`. Compare both outputs immediately before NASA's normalization squaring.

### B. Dropout statistics containing NaNs

**Lines 487–495; `src/whiten.h:90–94`.**

A nonfinite statistic is counted, but NaN ratios are treated as zero and do not themselves prevent `ok`. The whitening interface says that nonfinite normalization can correspond to MATLAB turning a square root complex.

The appropriate behavior for the separate dropout routine cannot be inferred from the interface alone.

**Settling test:** Construct a case in which a step-pulse normalization becomes nonfinite while the transit-pulse normalization remains valid. Compare the original Octave dropout routine's decision and duration validity against this driver.

Also test a finite numerator divided by zero, since the code counts the return from `wh_statistics`, not necessarily every nonfinite ratio produced afterward.

### C. Screening GPU fold equivalence

**Lines 665–670.**

The GPU build defaults to the screening implementation; the CPU build uses the full reference fold. No screening implementation was supplied, so equivalence cannot be established here.

**Settling test:** Compare all three paths:

1. `-DFOLD_CPU`;
2. GPU with `KR_FOLD_SCREEN=0`;
3. GPU with default screening.

Compare the entire per-period maximum, minimum and lag arrays, not merely the winning detection. Include all-zero input, heavily masked input, exactly two versus three usable events, tied phases, and MES immediately above and below 7.1.

The `peak` catalog and above-threshold period count require more than just preservation of the global maximum.

### D. Octave range reproduction in the de-emphasis ramp

**Lines 111–118, 122–132.**

The hand-written element-count approximation is not a general implementation of Octave's colon operator. It appears reasonable for the intended positive integer ramp lengths, but I cannot establish equivalence for all supported metadata from these listings.

**Settling test:** Compare the complete binary64 ramp vectors against Octave for `K=12`, the actual rounded safemode length (approximately 98), and integer `K=1..256`. Include discontinuities at the first and last cadences and overlapping ramps.

Run the same small test under MATLAB if DR25-level compatibility is part of the claim.

---

## Verified correct

The following are **verified correct by inspection**, within the stated input assumptions and supplied interfaces.

| Area | Lines | Assessment |
|---|---|---|
| Command-line threshold parsing | 382–390 | Rejects empty, malformed, nonfinite, nonpositive and range-error values. |
| Detection comparison | 674–678, 729–732 | MES is promoted from float to double and compared against the same double threshold using `>=`. The period count and detection decision agree. |
| Dropout threshold comparison | 491–494, 766–767 | Strict `>` agrees with the documented “exceeds” rule. Positive infinity triggers the fallback for a finite threshold. |
| Period ties | 674–679 | Strict improvement retains the first, shortest period on equal maxima, assuming finite fold output. |
| Duration ties | 697–704 | Longer duration wins equal MES, independently of the duration-vector ordering. |
| First-pass versus later-pass bookkeeping | 681–705, 768 | `best` remains the first-pass winner; `pb_*` is reset each pass. Later detections do not overwrite `best`. |
| Original fold input preservation | 608–615, 715–727 | Deep copies are made before masking. The original MES and event count use the current winner's period, lag and duration, not the previous winner's. |
| Cross-duration origin offset | 209–210, 525–530 | The sign of `(orig[kd] - orig[k])` is correct for converting a detection center into another duration's sample coordinates. |
| Strict mask endpoints | 213–216 | `floor(lower)+1` and `ceil(upper)-1` correctly implement a strictly open interval, subject to the numerical center issue in finding 8. |
| Edge clipping and previous transit | 211–217 | Includes a previous-period transit whose window overlaps the beginning, clips both array boundaries, and avoids writing index `nsr`. |
| Cumulative masks | 736–759 | The ordinary path retains previous masks; the rewhitening path reapplies all detections after rebuilding inputs. No off-by-one in detection-history indexing. |
| Event indices | 715–723; `kfold.h:69–73` | `kf_find_ses` returns zero-based indices, and the driver correctly uses them without another subtraction. |
| SES timestamp indexing | 552–565 | Zero-based super-resolution sample index is converted to days without an erroneous additional cadence. |
| Grid truncation protection | 93–102, 654–655, 766 | The grid cap does not silently truncate the searched grid; reaching it produces a nonfinal status. |
| Masked fraction baseline | 614, 725–727 | For ordinary mask-only passes, the denominator is the original number of usable samples in the winning duration. |
| Injection maximum initialization | 617–625 | The `!(m <= M)` idiom correctly accepts the first finite value when the initial maximum is NaN. |
| Basic slot exclusion | 316–325 | With a consistent lock directory and ordinary local `flock` semantics, two processes cannot acquire the same slot simultaneously. Failed attempts close their descriptors. |
| Early process termination | 319–324, 673 | No persistent file-lock leak from returning or exiting after acquisition: the kernel closes the process's descriptors. Persistent lock filenames are not themselves held locks. |
| Slot-to-device arithmetic | 280–281, 312–313 | For a consistent visibility list, `G × slots` and `slot % G` distribute exactly the configured number of slots to each GPU. |

### Integer and buffer-size audit

For **70,000 cadences, 14 durations, `sr=3`**:

- `nsr = 210,000`, comfortably below `KF_MAX_N = 4,194,304`.
- The largest ordinary trial period is approximately 105,000 super-resolution samples, far below `KF_MAX_PERIOD`.
- Q40 positions are comfortably inside signed 64-bit range.
- Each float fold-input array occupies 840,000 bytes.
- Both input vectors, all 14 durations, and their original copies occupy approximately **47.0 MB** combined.
- The grid cap of `2^21` fits the period counters and their allocation expressions.
- The event-list capacity calculation has ample margin for the ordinary Kepler minimum period.
- The 4,096-element step-pulse buffer is substantially larger than needed for either DR25 or the documented extended duration range at Kepler cadence.
- The detection-history arrays have adequate capacity for a valid bounded `maxpass`.

**Verified correct:** I found no ordinary-dimension integer overflow or undersized allocation in these paths. This conclusion does not extend to malformed metadata or unrestricted environment values.

---

## MATLAB versus Octave compatibility

I found **no independently established MATLAB-versus-Octave discrepancy in this driver** from the supplied listings. There are, however, distinctions the validation report should preserve:

- The Q40 phase construction is an explicitly documented departure from NASA's running floating-point phase sum (`src/kfold.h:11–13`).
- The multiple-planet masking and optional rewhitening algorithms are approximations of DV, not demonstrated literal ports of DV.
- The handcrafted colon-range implementation and the discontinuity row-vector behavior need the targeted reference tests above.
- A successful comparison against NASA running under Octave establishes compatibility with that execution environment, not automatically with the original DR25 MATLAB execution.

I would also retain the explicit `det` field rather than reconstructing detection decisions from printed MES. For example, `7.1f` is approximately `7.099999904632568`, which fails a double-precision threshold of `7.1` while printing as `7.100000`. **The current comparison is internally consistent; the formatted number alone is not sufficiently precise to reproduce it.**

## Recommended release gate

Before launching the production run, I would require:

1. **Fail closed on incomplete searches and operational whitening errors** — findings 1–5 and 9.
2. **Validate the dump and injection association** — findings 6, 7 and 16.
3. **Exercise the actual GPU-slot/device-binding configuration under concurrent load**, including a deliberately stalled output writer.
4. **Run a synthetic two-planet regression** with different pulse-width parities, an event near each endpoint, a quarter-boundary transit, and a mask exactly touching an integer sample.
5. **Compare CPU, unscreened GPU and screened GPU results** on identical saved fold inputs.

The existing whole-star comparisons are valuable evidence for the ordinary numerical path. They are much less likely to expose the failure paths identified here, several of which can produce a normal-looking `star ... ok` without completing the intended scientific calculation.
