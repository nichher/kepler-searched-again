# Review verdict

**I would not launch the full 200,000-star run yet.** The biggest risks are in orchestration, not numerical computation. The current collector can permanently lose successfully computed results, and the launcher can spend money on pods that never start useful work.

At $0.22/hour, $200 buys approximately **909 pod-hours**, requiring an average throughput of **220 stars per pod-hour**, including setup, failures and idle time. There is little room for systematic waste.

This is a static review of the supplied files; I have not executed the pipeline or verified Runpod's API behavior experimentally. Line numbers below refer to the supplied listings.

## 1. Results collection and integrity

### 1. Critical — Pods are deleted before results are durable

**`.github/workflows/runpod-pilot.yml:77–83`**

The collector touches `/root/collected` and deletes each finished pod before committing or pushing anything. All results exist only on the ephemeral Actions runner until the entire collection loop completes.

**Scenario:** Five pods are collected and deleted. The sixth stalls until the workflow's 60-minute timeout. All five completed pods' newly collected results are lost. A rejected Git push has the same effect, and line 83 misleadingly reports `"nothing new to commit"`.

**Smallest fix:** Record finished pod IDs, successfully commit and push their verified results, then release those pods. Treat push failure as fatal. Distinguish an unchanged working tree from a failed commit or push.

### 2. Critical — Completion race loses the last stars

**`.github/workflows/runpod-pilot.yml:71–80`; `scripts/pilot_pod_run.sh:38–39`**

The collector creates the archive **before** checking whether the pod is done.

**Scenario:** The archive contains 990 of 1,000 stars. While it is being transferred, the last ten finish and `/root/done` appears. The collector sees the marker and deletes the pod with only 990 stars copied.

**Smallest fix:** Read the completion marker **before** creating the snapshot. Only a snapshot initiated after observing completion may authorize deletion. Verify the final KIC set against the assigned shard.

### 3. High — Snapshots are inconsistent, and failed transfers can corrupt previously collected results

**`.github/workflows/runpod-pilot.yml:71–81`; `scripts/search_star.sh:11–16`; `scripts/pilot_star.sh:10–15`**

Three related defects:

- `tar` does not participate in the writers' lock, so `status.txt`, `fold.txt` and `check.txt` can describe different sets of stars.
- Remote archive creation and chunk execution statuses are ignored. The offset advances by 60,000 regardless of bytes received.
- Extraction happens directly over the existing results directory. A truncated archive can overwrite some files before `tar` reports failure. Line 83 can then commit that damaged directory.

**Scenario:** A transfer fails halfway through `fold.txt`, replacing a previously good snapshot with a truncated file.

**Smallest fix:** Create an immutable snapshot under the writer lock, check archive creation, transfer with verified chunk lengths and a final SHA-256, extract into a fresh temporary directory, validate it, then replace the previous snapshot. Initialize optional output files or explicitly handle their absence.

### 4. High — Repeated launches and overlapping collectors are not idempotent

**`.github/workflows/runpod-pilot.yml:7–15, 30–44, 62–83`**

There is no workflow concurrency control, existing-pod reconciliation or unique run identity. Results are keyed by pod name rather than an immutable execution ID.

**Scenario:** A launch is rerun after an Actions failure. A second pod may process the same shard. Both executions map to the same results directory. Meanwhile, two collectors can overwrite `/root/res.b64` during each other's transfers and race their Git pushes.

**Smallest fix:** Serialize launches and collectors appropriately, persist a run/shard manifest with pod IDs, reconcile before creating pods, and include a unique run ID in result paths. Use snapshot-specific remote filenames.

### 5. High — A failed or incomplete search is recorded as successful

**`tools/kr_search.cu:217–220, 241, 255–256, 297–301`; `scripts/search_star.sh:38–46`**

`kr_search` returns zero for both `fold-input` and `dropout-check`. The shell copies their output to the failure directory but still appends it to the normal fold results and writes `ok`.

Additionally, if every duration is invalid, `status_ok` remains true and the program can emit `best` with MES `-1` and status `ok`.

**Scenario:** A star requires the NASA dropout fallback. No fallback is scheduled, yet progress reports it as successfully searched and its uncorrected fold results enter the main dataset.

**Smallest fix:** Require an exact `star <expected-KIC> ok` record before accepting output. Track successfully folded durations and reject zero-valid-duration searches. Record fallback-required stars separately and actually enqueue them for the NASA path.

### 6. High — The output lock does not make a star's results transactional

**`scripts/search_star.sh:11–22, 46–47`; `scripts/pilot_star.sh:10–21, 44–45`**

`flock` prevents cooperating writers from interleaving, but lock acquisition and individual writes are unchecked. The worker removes its original files regardless.

**Scenario:** Disk space runs out during `cat >> fold.txt`, or a worker is killed after writing its fold records but before writing its status. The shared files become inconsistent, and the original result may be discarded.

**Smallest fix:** Write each star's complete result into a temporary per-KIC directory and atomically rename it into a completed-results directory. Aggregate those immutable records for collection. At minimum, check every lock/write operation and retain the work directory on failure.

### 7. High — No reconciliation between assigned stars and completed stars

**`.github/workflows/runpod-pilot.yml:26, 48–57`; `scripts/pilot_pod_run.sh:35–39`**

Launch succeeds if **any** pod launches. The pod runner ignores the exit status of `xargs` and unconditionally marks the shard done.

**Scenario:** Twenty pods are requested, but only seventeen launch. Alternatively, a worker is killed without writing a status record. The workflow can finish successfully without identifying the missing stars.

**Smallest fix:** Persist the expected KIC list for every shard, require every requested shard to be accounted for, and compare expected IDs with unique terminal status records before declaring completion. Maintain an explicit retry list for failed and missing KICs.

### 8. High — Duplicate and zero-padded KICs can produce incorrect results

**`.github/workflows/runpod-pilot.yml:26`; `scripts/search_star.sh:6–9`; `scripts/pilot_star.sh:5–8`**

The input filter accepts duplicates and leading zeros. Duplicate KICs on the same pod share a work directory, including the initial `rm -rf`. Bash's numeric `printf` also interprets leading-zero integers as octal.

**Scenario:** Two workers process the same KIC concurrently and remove each other's files. A zero-padded KIC can produce a different numeric download ID or a formatting error.

**Smallest fix:** Canonicalize IDs as decimal, validate their range, reject duplicate canonical IDs before sharding, and use decimal conversion explicitly, e.g. `"$((10#$KIC))"`. Check the FITS target identifier against the requested KIC.

## 2. Cost and unattended operation

### 9. High — Setup failures leave paid pods idle until `stopAt`

**`.github/workflows/runpod-pilot.yml:27–28, 45–50`; `scripts/pilot_pod_run.sh:13–27, 39`**

The container's main process only notices `/root/done` and `/root/collected`. Every early setup failure exits the background runner without creating either marker.

**Scenario:** NASA download or CUDA compilation fails five minutes after startup. The pod can sit idle for nearly the remaining four hours. `terminateOnExit` does not help because the container's main process is still running.

**Smallest fix:** Install an `EXIT` trap at the start of the runner that records its exit status and creates a terminal marker on both success and failure. Give failed setups a short collection grace period. Add a startup deadline independent of the worker.

### 10. High — Launch success is reported without confirming that work started

**`.github/workflows/runpod-pilot.yml:45–52`; `scripts/runpod_lib.sh:2–4, 23–28`**

Readiness polling falls through after exhausting its attempts. Upload verification checks whether the hash appeared in stdout, even if subsequent extraction failed. The launch command backgrounds the entire `&&` chain, and the workflow never verifies its eventual success.

The entire shard is also passed as one command argument, unlike the chunked source upload.

**Scenario:** A sufficiently large shard exceeds an argument or exec-request limit, or extraction fails after printing the correct hash. The launcher increments `launched`, but no worker runs.

**Smallest fix:** Require successful readiness, transport, remote exit status and extraction. Upload shards using the same verified chunk mechanism as source. Have the runner create a startup acknowledgment and verify it before counting the pod as launched. Delete or reconcile failed starts.

### 11. High — The $200 budget is not actually enforced

**`pilot.conf:5–7`; `.github/workflows/runpod-pilot.yml:30–57`; `scripts/runpod_lib.sh:4`**

`stopAt` limits an individual pod's runtime, not aggregate expenditure. GPU/cloud fallbacks have no price ceiling, prices are only printed, and deletion HTTP failures are not enforced.

**Scenario:** A fallback GPU costs substantially more than $0.22/hour, or a failed upload's pod is not deleted before another placement is attempted. The pipeline can exceed the assumed budget while every pod individually respects its expiration.

**Smallest fix:** Set a maximum acceptable hourly rate, maintain a persistent expenditure/reservation ledger, and refuse placements exceeding the remaining budget. Verify deletion responses and reconcile uncertain create/delete outcomes before retrying.

### 12. High — The bit-exactness gate does not gate anything

**`scripts/pilot_pod_run.sh:28–31`**

`$?` is the exit status of `tail`, not Octave or `timeout`. Even a correctly captured failure would currently only be printed.

**Scenario:** The unit check finds a BLAS-dependent discrepancy, crashes, or exceeds 900 seconds. The pod proceeds to search its entire shard with an unvalidated implementation.

**Smallest fix:** Capture the Octave exit status using `${PIPESTATUS[0]}` immediately after the pipeline, and abort on failure. Alternatively, write the test output to a log and check `timeout` directly before displaying the log.

### 13. High — Manual collection cannot guarantee recovery before expiration

**`pilot.conf:6`; `.github/workflows/runpod-pilot.yml:7–9, 27, 37–40, 58–83`**

There is no automatic checkpoint schedule or coordination between the run deadline and collection. The two-hour grace period is not guaranteed when `stopAt` arrives sooner.

**Scenario:** A pod completes at hour 3:55 of a four-hour rental. The operator's next collection is at hour 4:10. The pod may already be unavailable through the exec API.

**Smallest fix:** Automate periodic collection/checkpointing, stop assigning new work sufficiently before expiration, and reserve time for a final verified transfer. Prefer durable off-pod checkpoints rather than relying on container lifetime.

## 3. Scale and input robustness

### 14. High — A partial MAST directory listing can silently remove quarters

**`scripts/search_star.sh:25–32`; `scripts/pilot_star.sh:24–31`; `tools/export_tps.py:11–18, 29–34`**

The directory-listing pipeline returns the status of `sort`, masking a failing `curl`. Any nonempty list is accepted. The exporter legitimately represents missing quarters as gaps, so it cannot distinguish missing observations from failed discovery.

**Scenario:** The HTTP connection fails after listing six of seventeen available quarters. Those six download successfully. The remaining quarters become gaps and the star can receive an apparently valid but scientifically incomplete result.

**Smallest fix:** Download the listing into a temporary file, require successful completion before parsing it, and verify all discovered products were retrieved. Where available, compare against an authoritative product manifest rather than assuming a fixed quarter count.

### 15. Medium — Individual stars have no overall execution deadline

**`scripts/search_star.sh:26–38`; `scripts/pilot_star.sh:25–37`; `scripts/pilot_pod_run.sh:38–39`**

Curl has per-attempt limits, but there is no deadline for the complete star, Python conversion, Octave or GPU search.

**Scenario:** A pathological light curve hangs Octave. Other workers finish, but `xargs` waits indefinitely, preventing the completion marker and consuming the remainder of the rental. Repeated MAST timeouts can have a similar effect.

**Smallest fix:** Apply a measured per-star wall-clock deadline with a kill grace period and explicit timeout status. Limit cumulative download retries and back off across workers when MAST is failing.

### 16. Medium — Parallelism ignores memory and GPU capacity

**`scripts/pilot_pod_run.sh:32–38`; `.github/workflows/runpod-pilot.yml:38–40`; `tools/kr_search.cu:198–216, 257–268`**

The concurrency limit considers only CPU quota. With 27 workers and 32 GB RAM, the nominal allowance is approximately 1.19 GB per worker before system overhead. Independent searches also create concurrent CUDA workloads.

**Scenario:** Several memory-intensive Octave stars overlap, or many workers enter GPU folding together. Memory pressure can kill workers or cause fold failures even though CPU concurrency is correct.

**Smallest fix:** Measure peak RSS and GPU memory on representative difficult stars. Cap concurrency using both CPU and cgroup memory limits; separately limit concurrent GPU searches if measurements require it.

### 17. Medium — Collection architecture hits practical transfer and Git limits

**`.github/workflows/runpod-pilot.yml:15, 71–83`; `tools/kr_search.cu:279–300`**

Every collection retransmits each pod's complete history through sequential 60 kB calls. Fold output is stored in one ever-growing text file.

**Scenario:** A 100 MB compressed snapshot requires roughly 2,223 exec requests after base64 expansion. Multiple such pods can exceed the one-hour workflow timeout. Independently, an individual uncompressed result file exceeding GitHub's 100 MiB file limit can cause push rejection.

**Smallest fix:** Rotate results into immutable bounded-size batches and collect only unseen batches. For the full run, use durable object storage for result payloads and keep manifests/checksums in Git.

## 4. Scientific equivalence

### 18. Medium — Empty-discontinuity behavior differs from NASA's `min`

**`tools/kr_search.cu:103–117`; `tps/search/mfiles/collect_cadences_to_deemphasize.m:67–75`; `tps/search/mfiles/set_deemphasis_parameter.m:57–71`**

NASA always evaluates the minimum against the discontinuity parameter vector. With no discontinuities, that vector is still all ones. The C code skips the minimum entirely when `ndisc == 0`.

**Scenario:** An otherwise unmasked cadence has an initial NaN deemphasis parameter. Octave's minimum against one produces one; C preserves NaN, which propagates into the correlation and can invalidate fold inputs. Values greater than one also differ.

**Smallest fix:** Apply `dp[i] = fmin(dp[i], 1.0)` when there are no discontinuities, or perform the common minimum unconditionally. This difference is dormant if initial parameters are guaranteed finite and within `[0,1]`.

### 19. Medium — Reaction-wheel zero-crossing configuration is silently ignored

**`tests/octave/pilot/stitch_dump.m:55–57`; `tools/kr_search.cu:101–103, 166–183, 207–208`; `tps/search/mfiles/initialize_deemphasis_weights.m:65–76`**

The dump records `zero_cross`, but the C reader never parses it and the de-emphasis routine has no zero-crossing index input.

**Scenario:** A configuration enables zero-crossing deweighting. NASA removes those cadences, while the C search retains them unless they happen to be masked for another reason.

**Smallest fix:** Parse the flag and reject unsupported enabled configurations. If enabled operation is required, export and include the corresponding indices. The supplied configuration description does not establish its actual Boolean value, so I would verify that before classifying this as an active DR25 discrepancy.

### 20. Medium — Dropout statistics calculation errors are ignored

**`tools/kr_search.cu:228–240`; `src/whiten.h:21–23, 90–94`**

`wh_statistics()` has a documented return status, but the dropout loop ignores it and immediately consumes its output arrays.

**Scenario:** A statistics call returns an input/error condition without producing usable output. The search can evaluate stale or invalid statistics and incorrectly conclude that the NASA fallback is unnecessary.

**Smallest fix:** Check the return value. Reject actual calculation errors and explicitly handle the documented non-finite-output case according to NASA's NaN semantics, rather than treating all outcomes as successful.

### What appears correct

I would **not** flag the following as discrepancies based on the supplied code:

- **Long gaps:** The strict `> 125` threshold, inclusive lengths, boundary cases and preliminary minimum-ramp comparison match `update_deemphasis_parameter_for_long_gaps.m:55–100`.
- **Vector orientation:** The unusual distinction between row and column discontinuity vectors in `kr_search.cu:105–114, 207` correctly reproduces NASA's `[d d]` concatenation and subsequent first-two-column indexing for vector inputs.
- **Super-resolution:** Repeating each weight three consecutive times matches NASA's `repmat`, transpose and column-major flattening.
- **Weight application:** Multiplying correlation once and zeroing normalization only at zero weight matches the executable MATLAB code in `apply_deemphasis_weights.m:74–79`, notwithstanding its misleading introductory comments.
- **Dropout shortcut:** For valid, equivalent statistics, neither a dropout nor a flare can be detected without a statistic strictly exceeding `1e6` (`detect_pixel_sensitivity_dropouts.m:264–267`). A global maximum is therefore a valid conservative fallback gate. The problem is that the shell currently accepts fallback-required results as final, not that the shortcut omits the subsequent veto logic.

I would still add differential tests for both ramp lengths, overlapping and edge-touching ramps, 125/126-cadence gaps, empty discontinuities, NaNs, both vector orientations, and threshold equality. The supplied header alone is insufficient to establish exact numerical equivalence of the underlying dropout statistics implementation.

## 5. Operational security baseline

For the production run, I would use protected deployment environments, scope the Runpod credential to the steps that need it, separate launch permissions from results-publishing permissions, and run downloaded-data processing without deployment credentials and with least privilege. Pin and independently verify scientific dependencies and validate input file identity, dimensions and resource limits before processing.

I have not treated this as a security vulnerability assessment.

## The three changes I would make first

1. **Make collection transactional.** Observe completion before snapshotting, verify an immutable snapshot against the shard manifest, publish it durably, and only then delete the pod. This eliminates the largest permanent-data-loss risks.
2. **Make execution accountable per KIC.** Canonicalize and deduplicate inputs, publish atomic per-star results, enforce the unit-test gate, reject non-OK searches, and reconcile every assigned KIC into success, failure or retry.
3. **Make pod lifecycle and spending accountable.** Reconcile existing pods before launch, confirm worker startup, terminate failed setups promptly, automate checkpointing and enforce a persistent aggregate budget.

Until those three changes are in place, a green Actions run is not reliable evidence that the requested stars were searched correctly, that their results survived, or that the run stayed within budget.
