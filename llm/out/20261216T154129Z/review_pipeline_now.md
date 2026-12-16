# Review: per-star pipeline and rented-machine scripts

**Verdict: I would fix the rental lifecycle and result-publication issues before starting the full survey.** There are several paths to losing completed work while reporting a successful run, and the two machine-destruction mechanisms do not provide the guarantees claimed in the comments.

This is a static review of the supplied listings. I have not executed the scripts, contacted Vast.ai, or examined the unlisted downstream consumers. I distinguish definite code defects from questions requiring a reference-data or integration test.

## 1. Rental lifecycle and billing

### 1. Critical — An instance can be created without ever acquiring a local destruction trap

**Files:** `scripts/kbonus_vast_machine.sh:40–45`, `scripts/vast_bench.sh:34–39`

The trap is installed **after** the create request succeeds, its output is captured, and `jq` extracts an instance ID.

For example:

1. Vast accepts the creation request and allocates the instance.
2. The connection drops before the CLI receives the response, or the response cannot be parsed.
3. `iid` is empty and the script exits 2 without a destruction trap or a ledger entry.

Cancellation between creation and trap installation has the same problem. The on-start guard is not sufficient protection: an instance that fails to reach the point of executing its on-start command cannot rely on that guard.

**Smallest fix:** Assign a genuinely unique rental label, record the pending rental, and install cleanup **before** issuing the creation request. If cleanup has no known ID, reconcile against instances carrying that unique label, allowing for API propagation delay. Add an independent scheduled reconciler for expired rentals; no in-process shell trap can cover runner loss or `SIGKILL`.

### 2. Critical — Both destruction mechanisms can fail silently

**Files:** `scripts/kbonus_vast_machine.sh:40,44`, `scripts/vast_bench.sh:34,38`

The remote guard makes one `curl -s` request. It has no HTTP failure check, retry policy, or timeout. An HTTP 500 is a successful `curl` exit by default. A transient network failure at the deadline leaves the instance running.

The local trap suppresses both destruction attempts' output and does not verify that the instance disappeared. Its failure also does not reliably turn an otherwise successful script into a failed job.

Concrete scenario: the controller is cancelled, and the guard encounters a temporary Vast API outage when its sleep expires. There is no further destruction attempt.

**Smallest fix:**

- Give the guard bounded request timeouts, HTTP failure handling, and repeated deletion attempts.
- Make local cleanup retry, report failures visibly, and verify disappearance by querying the provider.
- Preserve the original run status, but return a failure if destruction cannot be confirmed.
- Have the independent reconciler from finding 1 handle unresolved instances.

Also test the actual image and Vast environment to confirm that the guard process survives on-start completion and receives the documented container ID and API key. Those facts cannot be established from these listings.

### 3. High — The guard and controller deadlines do not cover the same interval

**Files:** `scripts/kbonus_vast_machine.sh:32–40,48–65,68,77–82`, `scripts/vast_bench.sh:26–34,42–59,62–66`, `scripts/pilot_pod_run.sh:72,85,95–107`

The guard starts during instance startup. The controller's run deadline starts **after SSH readiness and uploading**. The calculation of `need_min` ignores that difference.

With the defaults:

- `need_min = 15 + 30 + 60 + 20 = 125` minutes.
- The raised guard is actually 2.08 hours, or 124 minutes 48 seconds, because `bc` truncates.
- If SSH readiness and upload consume 20 minutes after the guard starts, only about 105 minutes remain.
- A star started at the end of the 45-minute setup/search window can still be running when the guard fires, even before allowing time to copy results.

There are additional inconsistencies:

- `STAR_TIMEOUT=2h` is accepted by GNU `timeout`, but the guard parser extracts `2` seconds.
- A controller-side `STAR_TIMEOUT` environment variable affects the calculation but is not necessarily transmitted to the pod.
- `-k 60` adds a possible minute.
- KBonus vetting has no corresponding time allowance.

**Smallest fix:** Use a single validated timeout value in integer seconds, transmit that same value to the pod, and calculate the guard in integer seconds. Include bounded startup/upload time, termination grace, optional vetting, and final collection. Anchor controller deadlines to the same rental lifecycle, rather than independently starting the clock after upload.

### 4. High — Network operations can prevent the controller from reaching cleanup

**Files:** `scripts/kbonus_vast_machine.sh:48–59,63,66,72,77–89`, `scripts/vast_bench.sh:42–53,57,60,63–72`

The initial SSH probe has a connection timeout, but the subsequent SSH helper and `scp` operations have no overall deadline. Neither do the Vast CLI calls in these scripts.

`ServerAliveInterval` does not bound a command running on a responsive SSH server. For example, a remote `tar` blocked on storage can leave the SSH connection healthy indefinitely. The polling loop cannot check its elapsed-time limit while blocked inside that call.

**Smallest fix:** Put explicit wall-clock limits around provider calls, SSH commands, and transfers, including final collection and destruction. Use appropriate connection and keepalive options consistently. Count timed-out pulls as failures.

## 2. Result collection and retry completeness

### 5. High — A failed pod run is reported as a successful rental job

**Files:** `scripts/pilot_pod_run.sh:17,27–29,42–44,52–56`, `scripts/kbonus_vast_machine.sh:77–94`, `scripts/vast_bench.sh:63–77`

The pod correctly writes `/root/exit_status` and `/root/done` even on failure. Neither controller reads the exit status.

For example, the gap-filling unit gate fails and the pod exits 2. The controller sees `/root/done`, performs best-effort collection, prints `done`, and normally exits 0.

The same happens after the controller's own polling timeout: `break` is treated like normal completion.

**Smallest fix:** Track whether the loop ended because of completion, timeout, or loss of contact. On completion, retrieve and validate `/root/exit_status`. Always attempt salvage, but return nonzero after collection if the remote run failed, never completed, or its status cannot be established.

Keep the intentional policy of treating optional vetting failure separately if desired.

### 6. High — Batch loss and checksum failures do not fail the job

**Files:** `scripts/kbonus_vast_machine.sh:85–94`, `scripts/vast_bench.sh:68–77`

Batch-generation failure, failed `scp`, and checksum mismatch are logged but not acted upon. A checksum-mismatched archive remains in the results directory. An empty or truncated `batches.txt` can also leave the verification loop checking fewer batches than intended.

A particularly bad case is `vast_bench.sh`: the only result transfer fails, the script prints `done`, and the EXIT trap destroys the machine holding the sole copy.

**Smallest fix:** Make collection transactional:

1. Require successful manifest generation.
2. Download to temporary names.
3. Verify every expected archive before publishing it.
4. Retry failed transfers within the collection deadline.
5. Quarantine or remove invalid archives and return nonzero if collection remains incomplete.

Run destruction regardless of collection success, but never label incomplete collection successful.

### 7. High — `vast_bench.sh` has no periodic result pull

**File:** `scripts/vast_bench.sh:62–72`

Contrary to the review's stated requirement, this script only polls for completion. It copies results after the polling loop finishes.

If the rented host dies after 90 minutes of successful work, all 90 minutes can be lost. `PULL_MIN` has no effect.

**Smallest fix:** Share the periodic snapshot implementation with the KBonus controller, incorporating the extraction fix below.

### 8. High — A failed live extraction can damage the previous good snapshot

**File:** `scripts/kbonus_vast_machine.sh:71–75`

The code verifies that `new.tgz` can be listed, then extracts **over the existing live directory**:

```bash
tar xzf "$d/live/new.tgz" -C "$d/live" && rm -f "$d/live/new.tgz"; fails=0
```

The semicolon makes `fails=0` unconditional within this branch.

For example, local disk space runs out during extraction. Existing result files may already have been replaced or truncated. The pull is nevertheless logged as successful, and a collector checking file existence can count damaged files as completed.

**Smallest fix:** Extract into a fresh staging directory, check extraction success, then publish the snapshot or individually rename verified staged files into the live directory. Reset `fails` only after successful publication.

For vetting results, also avoid treating an in-progress `vetres` directory as a completed vetting result.

### 9. High — The retry manifest can silently omit requested stars

**Files:** `scripts/pilot_pod_run.sh:64–66,92–94`, `scripts/kbonus_vast_machine.sh:89`, `scripts/vast_bench.sh:72`

The canonicalization pipeline discards all lines that do not exactly match `^[0-9]+$`, without checking for rejected records or pipeline failure.

Concrete inputs:

- A Windows-format list containing `1234567\r\n` produces no matching line.
- An unreadable or missing list produces an empty output file through the shell redirection.
- A list containing valid stars and one accidentally space-suffixed ID silently loses that ID.

The controller then requests `expected.txt` from this already-filtered remote list, and even failure to fetch it is ignored. A retry calculation based on that manifest cannot recover omitted stars.

**Smallest fix:** Canonicalize and validate the assignment **locally before renting**, explicitly handling CRLF and the intended whitespace policy. Reject malformed records, read failures, and an unexpectedly empty list. Persist that canonical assignment as the authoritative expected list before upload. Compare it with the pod's manifest rather than depending on the latter.

The precise treatment of `fail` and `fallback` records in retries requires the unlisted collector. Test it with one `ok`, one `fail`, one `fallback`, and one absent star.

### 10. High — The worker pool hides infrastructure failures

**File:** `scripts/pilot_pod_run.sh:84–94,108–109`

`one()` returns 0 unconditionally except for the explicitly handled early return, which is also successful. Failure to create or rename its synthetic failure record is ignored. The `xargs` exit code is merely printed, and the script ultimately exits 0.

For example, make `/root/out/tmp` unwritable. The star cannot publish its result, the wrapper cannot publish its failure record, and the pod still reports success.

**Smallest fix:** Continue treating a successfully recorded ordinary star failure as handled if that is the batch policy. But return nonzero when the wrapper cannot create a valid result record, and propagate `xargs` infrastructure failures. Reconcile the resulting records against the canonical assignment, accounting explicitly for STOP_NEW omissions.

## 3. Parallelism, work directories, and result integrity

### 11. High — Atomic rename does not guarantee that the result is complete

**Files:** `scripts/star_common.sh:25–29`, `scripts/search_star.sh:26`

The final `true` in the output group masks failures of `echo`, `cat`, and `sed`:

```bash
{ echo ...; ... && cat ...; ... && sed ...; true; } > ... && mv ...
```

If storage fills after the `status KIC ok` header was written, `cat` can fail while copying the fold results. The group still succeeds, and `mv` publishes the truncated file. Subsequent runs can preserve it as an existing `ok` result at `star_common.sh:19–20`.

The injection-record append at `search_star.sh:26` is similarly unchecked.

**Smallest fix:** Make the output group return failure on any required write or copy failure, and only rename on success. For example:

```bash
{
    printf 'status %s %s\n' "$KIC" "$1" &&
    { [ ! -s "$W/fold.txt" ] || cat "$W/fold.txt"; } &&
    { [ ! -s "$W/check.txt" ] || sed 's/^/check /' "$W/check.txt"; }
} > "$OUT/tmp/$KIC.txt" &&
    mv -f "$OUT/tmp/$KIC.txt" "$OUT/stars/$KIC.txt" ||
    { echo "$KIC: cannot publish result" >&2; exit 1; }
```

Check the injection append separately. The existing same-filesystem rename design is otherwise sound.

### 12. High — The wrapper defeats the per-star lock

**Files:** `scripts/star_common.sh:13–23`, `scripts/pilot_pod_run.sh:84–89`

Suppose a star is already running and another invocation encounters its lock.

The second invocation correctly exits 3 at `star_common.sh:17`. But `one()` then sees no finished file yet, writes a synthetic failure into the active star's result namespace, and executes:

```bash
rm -rf "/root/work/$1"
```

That deletes the first invocation's active workspace. The wrapper also uses the same temporary result filename as the real writer, without holding its lock.

Additionally, locks are scoped to `$OUT`, whereas workspaces are scoped to `$WORK_ROOT/$KIC`. Two invocations using different output directories can therefore acquire different locks but destroy one another's workspaces.

**Smallest fix:** Treat exit 3 as a contention condition, never as permission to clean up or publish a failure. Any wrapper-side publication or cleanup must acquire the same lock and recheck the result. Scope the lock to the actual shared workspace, or make each workspace unique to its invocation. Respect `WORK_ROOT` rather than hard-coding `/root/work`.

### 13. High — An outer timeout can leave Octave or GPU searches running

**Files:** `scripts/pilot_pod_run.sh:84–89`, `scripts/search_star.sh:18–19,24–25`, `scripts/star_common.sh:16–17`

GNU `timeout` normally establishes a process group. Here there are nested timeout supervisors: the outer star timeout and the inner Octave/search timeout.

When the outer deadline expires, the inner supervisor and its command can be in a separate process group and survive termination of the star shell. The wrapper then removes the workspace while those processes may still be running. Surviving descendants can also retain the inherited lock descriptor or consume a GPU slot.

**Concrete test:** Substitute a long-running dummy search that records its PID, use `STAR_TIMEOUT=2` and `SEARCH_TIMEOUT=60`, and check both the process tree and lock availability after outer timeout.

**Smallest fix:** Place each star in a separately killable and drainable process tree or cgroup, and ensure all descendants have terminated before cleanup. Alternatively, redesign the timeout supervision to use one coordinated process group, checking the `/usr/bin/time` grandchildren as well as the immediate commands.

### 14. Medium — Failed workspace initialization can reuse data from a previous attempt

**File:** `scripts/star_common.sh:13,22–23`

Neither the recursive removal nor the initial workspace creation is checked.

For example, if removing an old workspace fails because a directory is not removable, a new search can inherit old quarter files, an old `.inject` sidecar, or an old dump. The later pipeline assumes a clean workspace.

**Smallest fix:** Make directory creation and removal checked prerequisites. Prefer a fresh `mktemp -d` workspace per invocation, retaining the KIC in the directory prefix for diagnostics.

### 15. Medium — The KBonus cache can contain stale or incomplete quarter sets

**File:** `scripts/kbonus_download.sh:37–41`

The cache is updated by copying into an existing directory. It neither removes quarters absent from the new conversion nor checks copying success.

For example, a first run produces Q1–Q8. A rerun with a stricter `KB_MIN_PSFFRAC` produces only Q2–Q6. The cache can still contain old Q1, Q7 and Q8 files alongside the new manifest. A failed copy can leave a mixture of both generations.

The exact effect on vetting depends on whether the vetter enumerates files or follows the manifest exclusively.

**Smallest fix:** Build the complete cache entry in a fresh sibling directory and publish it as one generation only after every copy succeeds. On failure, leave the previous complete generation intact and explicitly report the cache failure.

## 4. Deployment and configuration correctness

### 16. High — Parallel fleet members share upload staging files

**Files:** `scripts/kbonus_vast_machine.sh:61–64`, `scripts/vast_bench.sh:55–58`

All invocations use `/tmp/pod.env`, even when their labels differ. Two concurrent launches on one controller can therefore upload each other's configuration.

A normal and an inverted run launched concurrently provide a concrete example: the normal run can acquire `KR_INVERT=1` from the inverted run. Both can produce superficially valid scientific results.

The archive paths are also shared for identical labels, and failures in the archive/list preparation chain are not checked before the next line runs. A failed `cp "$LIST"` can lead to uploading an archive without `stars.txt`.

**Smallest fix:** Allocate a private `mktemp -d` staging directory per launch. Quote all paths and require archive creation, list copying, environment generation, tar updates, and compression to succeed before uploading. Integrate staging cleanup into the existing destruction trap rather than replacing it.

### 17. High — `POD_ENV` serialization changes scientific settings

**Files:** `scripts/kbonus_vast_machine.sh:62`, `scripts/vast_bench.sh:56`, `scripts/pilot_pod_run.sh:21–22`

The controllers use unquoted expansion of `${POD_ENV:-}`, then the pod interprets the resulting text as shell source.

The project's own supported multi-injection syntax illustrates the problem:

```bash
POD_ENV='KR_INJECT=3,55000,100,2;5,55001,120,2'
```

The resulting `pod.env` contains an unquoted semicolon. When sourced, the first assignment is executed and the second injection is interpreted as a command. The source failure is then masked by `set +a` and the logging command. The run can proceed with only the first injection.

A configuration such as `KB_LIST=data/December pilot/list.txt` is also split incorrectly.

**Smallest fix:** Use an unambiguous configuration format that preserves values, such as one literal key/value record per line with a checked parser. If producing Bash assignments, serialize each value with proper shell quoting, for example `printf '%s=%q\n' "$key" "$value"` after parsing the input unambiguously. Fail the pod setup if configuration loading fails.

### 18. High — Pipeline selection can silently run the wrong scientific workflow

**Files:** `scripts/kbonus_vast_machine.sh:66`, `scripts/pilot_pod_run.sh:20,72–83`

The dedicated KBonus controller defaults to `PIPELINE=v2`, not `kbonus`. Without an explicit override, it searches the supplied PIDs as ordinary Kepler targets rather than invoking the KBonus downloader.

Separately, the pod initializes `STAR` to the v1 script and only switches for recognized pipeline strings. A typo such as `PIPELINE=kbonuss` silently selects v1.

**Smallest fix:** Default the dedicated KBonus controller to `kbonus`. Validate `PIPE` with an exhaustive `case` containing an error branch, and similarly validate `MODE`. Prefer validating these before renting.

### 19. Medium — Valid filesystem paths can break export or Octave evaluation

**Files:** `scripts/search_star.sh:18–19`, `tools/export_tps.py:45`

Two distinct quoting problems occur:

- `WORK_ROOT="/tmp/O'Brien"` produces an invalid Octave string literal in `--eval`. Shell double quoting does not escape Octave single quotes.
- `WORK_ROOT="/tmp/Kepler [DR25]"` introduces a glob character class in the Python directory portion of `glob.glob(f'{d}/*_llc.fits')`. The literal directory need not match that expression.

**Smallest fix:** Pass paths to Octave through environment variables and read them with `getenv`, or correctly escape Octave literals. In Python use `Path(d).glob('*_llc.fits')` or `glob.escape(d)` for the directory component.

### 20. Medium — The advertised download deadline is not an actual deadline

**File:** `scripts/star_common.sh:53–62`

`DL_TIMEOUT` is tested only **after** a complete file download, including retries and fallback.

For example, if 1,790 seconds have elapsed with `DL_TIMEOUT=1800`, the next file can still consume multiple 300-second attempts against S3 and MAST before the script notices the deadline.

This can exhaust the outer star timeout and activate the cleanup problems above.

**Smallest fix:** Calculate a remaining download budget before each attempt and enforce it around the complete retry/fallback operation. A single outer download supervisor is simpler than relying on per-attempt `curl --max-time`.

## 5. `tools/export_tps.py`: scientific and binary-output correctness

### 21. High — Duplicate cadences within a FITS file silently corrupt alignment

**File:** `tools/export_tps.py:45–53`

The overlap assertion examines arrays populated by **previous files**. It does not detect duplicate cadence numbers within the current file.

Consider:

```text
CADENCENO   TIME       PDCSAP_FLUX
1105        131.000    100
1105        NaN        200
1106        131.020    101
```

The `mid` and `present` assignments use only finite-time rows, whereas `flux`, `sig`, `qtr`, and `qual` use all rows. Cadence 1105 can therefore combine the first row's valid timestamp with the second row's flux and quality, and be marked present.

The identity and cross-file overlap checks are also ordinary Python `assert` statements. They disappear entirely under `python -O` or `PYTHONOPTIMIZE=1`.

**Smallest fix:** Explicitly reject repeated in-range indices before assignment:

```python
if np.unique(k).size != k.size:
    raise ValueError(f'{f}: duplicate CADENCENO')
```

Replace the KIC, cross-file overlap, and timestamp-count assertions with explicit checked exceptions. Perform the timestamp-count check before interpolation or writing any output, rather than at line 200.

### 22. Medium — The inverted written series is not necessarily the negative of the normal written series

**File:** `tools/export_tps.py:171–178,184–199`

The reflection is calculated from the original FITS flux, but normal runs serialize flux with six decimal places and inverted runs with 17 significant digits. The two inputs to NASA's stitching are therefore not necessarily reflections of one another.

A concrete example using representable single-precision fluxes:

```python
flux = [1.0, 1.0 + 2**-23, 1.0]
```

The median is 1. Normal serialization produces three values of exactly `1.000000`. Inverted serialization preserves the middle deviation of approximately `-1.19e-7`. One normalized series is flat; the other is not.

The same formatting difference also changes the serialized uncertainty column, despite the statement that uncertainties are unchanged.

**Smallest fix:** If the validated six-decimal normal format must remain, quantize the source flux to that same representation before computing the inversion median and reflection. Serialize uncertainties identically in both modes. Test the normalized signals with an appropriate floating-point tolerance.

If exact sign-negation of the normalized series is the actual contractual requirement, performing the inversion at the normalization stage is stronger than relying on pre-normalization reflection and subsequent floating-point arithmetic.

### 23. Medium — `KR_TABLE_BIN` is not implemented in the supplied exporter

**File:** `tools/export_tps.py:195–201`

The requested binary table copy is absent. There is no reference to `KR_TABLE_BIN`, no binary output path, and no binary write of `tab`.

Setting `KR_TABLE_BIN=1` has exactly the same behavior as leaving it unset. The injection signal binaries at lines 165–167 are unrelated.

**Smallest fix:** Implement the binary copy according to the consuming reader's documented layout, or explicitly reject the option until implemented.

Before implementing it, establish these three details from the reader:

- Row-major versus column-major storage.
- Numeric type and endianness.
- Whether the copy must reproduce the **serialized text values** or the higher-precision in-memory `tab`.

The third point matters for numerical validation: writing raw doubles from `tab` is not equivalent to reading back the existing `%.8f` timestamps and `%.6f` fluxes.

### 24. Medium — Random injection can be requested but silently omitted

**File:** `tools/export_tps.py:40–41,98–103`

The CLI makes KIC optional. Random injection is performed only when both `KR_INJECT_RANDOM=1` and `kic is not None`.

For example:

```bash
KR_INJECT_RANDOM=1 python3 tools/export_tps.py fits table.txt 1105 72531
```

This exports an ordinary non-injected light curve without reporting that the requested operation was skipped. That is particularly undesirable in an injection-recovery experiment.

**Smallest fix:** Require a KIC whenever random injection is enabled and fail explicitly if it is absent. The ordinary `search_star.sh` invocation already supplies one.

## 6. Scientific questions requiring reference tests

I would not classify these as established defects from the supplied files alone.

| Question | Relevant lines | Test that would settle it |
|---|---|---|
| Does the NASA input expect barycentric-referenced MJD or uncorrected spacecraft cadence MJD? | `export_tps.py:51–61,80–81,195–196` | Compare known DR25 `cadenceTimes` for one target against FITS `TIME`, `TIMECORR`, and the generated timestamps, including cadences near maximum barycentric correction. The arithmetic offset is correct; the physical time-coordinate convention needs confirmation. |
| Does inversion use exactly NASA's median population? | `export_tps.py:161,171–193` | Construct a quarter containing a finite-flux cadence with a NASA-excluded anomaly quality bit, plus leading, trailing and internal gaps. Compare the median and normalized segment produced by the actual Octave stitching code in normal and inverted runs. |
| Is a zero uncertainty valid or a target gap? | `export_tps.py:161` | Feed otherwise identical finite-flux cadences with uncertainties `0`, `-1`, `NaN`, and a positive value into the reference input construction. The exporter accepts zero. |
| Does optional single-cadence clipping respect physical adjacency? | `export_tps.py:21–35` | Put an isolated large excursion immediately beside a long gap, then beside a quarter boundary. The implementation compresses valid samples before constructing windows, so its neighbors need not be adjacent cadences. Decide whether this is intentional for `KR_CLIP_SINGLE`. |
| Does scrambling preserve the intended cadence-gap semantics? | `export_tps.py:65–78` | Scramble quarters of unequal length with internal missing timestamps and a completely absent source quarter. Check the moved flux, `present`, retained timestamps, and resulting segment boundaries against the intended false-alarm construction. `season_scramble.py` was not supplied. |

## 7. Verified correct

The following are **verified correct by inspection**, within the stated scope.

| Component | Verification |
|---|---|
| `star_common.sh:9–12` | Decimal KIC normalization using `10#` avoids Bash's leading-zero octal interpretation for ordinary Kepler IDs. Nine-digit padding is appropriate for the archive path. |
| `star_common.sh:11`, `pilot_pod_run.sh:85–86` | STOP_NEW's exit-99 convention correctly leaves an unstarted star without a synthetic failure file. |
| `star_common.sh:16–20` | The per-KIC nonblocking lock and existing-result check are ordered correctly for ordinary invocations sharing one output directory. The wrapper and cross-output-directory exceptions are identified above. |
| `star_common.sh:39–43,46–52,55–59` | The primary/fallback download selection, rejection of explicitly paginated S3 listings, and per-file S3-to-MAST fallback have the intended control flow. |
| `search_star.sh:9–10,24` | The threshold syntax screening rejects ordinary negative, zero and malformed values; the optional argument expansion preserves it as one argument. Numeric range validation still belongs in the consumer. |
| `search_star.sh:16–25,28–32` | The principal export, Octave and search command failures are checked. A missing or non-`ok` star line is not mislabeled `ok`; it is explicitly recorded as `fallback`. |
| `kbonus_star.sh:5–6` | The hook path is exported and positional arguments are forwarded correctly with `"$@"`. |
| `kbonus_download.sh:17–20,32–35` | Converter status 3 is distinguished from other conversion failures. Explicit search-period and pass-count overrides take precedence over KBonus defaults. |
| `pilot_pod_run.sh:35–44,51–56` | The listed build, CUDA smoke, GPU comparison and gap-filling unit gates stop the pod on failure. It is the controller's interpretation of that failure that is defective. |
| `pilot_pod_run.sh:65` | For well-formed decimal lines, leading-zero canonicalization and deduplication occur before parallel execution. |
| `export_tps.py:40–44,48–53,194–196` | Inclusive cadence indexing is correct: 1105 through 72531 produces 71,427 rows. Rows are positioned by `CADENCENO`, not by file-row order or assumed quarter length. |
| `export_tps.py:54–61,82–85` | Missing timestamps are interpolated internally and extrapolated at the stated cadence spacing externally. Filling timestamps does not accidentally turn absent cadences into observed ones. |
| `export_tps.py:80–81,195–196` | The BKJD offset is correctly calculated as **54832.5 days**. Start and end times are placed symmetrically at half a nominal long cadence around the midpoint. There is no half-day arithmetic error. |
| `export_tps.py:52–53,82,161,194` | A nonfinite timestamp creates a cadence gap; a nonfinite flux creates a target gap without automatically creating a cadence gap. Both flux and uncertainty are zeroed on target gaps. |
| `export_tps.py:65–68,91–97` | The incompatibility checks between scrambling, inversion and injection cover the documented combinations. |
| `export_tps.py:184–193` | In exact arithmetic, reflection about the median of the linearly interpolated segment commutes with interpolation and preserves that median. The serialization discrepancy is separate from this mathematical identity. |

## 8. MATLAB versus Octave

There is no demonstrated MATLAB/Octave numerical divergence in the supplied shell and Python code itself. The actual stitching functions, stand-ins, C/CUDA consumers and MATLAB reference structures are not included, so this review cannot certify their equivalence.

One provenance detail is worth correcting: **`scripts/pilot_pod_run.sh:33–34` conditionally edits NASA's `fill_outliers.m` in place.** If that substitution fires, the rental run is not literally using unmodified upstream code. Record the applied patch or resulting file hash and verify its expected signature after the substitution. The current unchecked `sed` can also succeed without making the intended change.

For the scientific release gate, I would prioritize an end-to-end test comparing the actual tables and post-stitch normalized series—not just the in-memory Python arrays—for normal, inverted, injected, and eventually binary-table runs.

---

**Recommended fix order:** rental reconciliation and verified destruction; transactional result publication and collection; authoritative local retry manifests; process-tree supervision and workspace isolation; configuration preservation; then exporter alignment and inversion precision. These changes address the largest risks to both the rental budget and the integrity of the survey.
