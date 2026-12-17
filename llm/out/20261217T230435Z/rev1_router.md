### 4bda30be: no bugs found
Checked `EXTRA_Q` export/quoting into the Vast query and the bench configuration in `vast.conf`.

### 30dc6244: no bugs found
Checked that the KBonus cuts are gated by `kbonus`, avoid duplicate legacy failures, and that the new test executes its assertions during pytest collection.

### 23e3f948
- **Severity:** medium
- **File/line:** `scripts/analysis/fa_oracle.sh`, diff lines 17–18 and 30–31
- **Failure:** If one vetting shard crashes or is OOM-killed, the trailing `tail` masks its exit status; the summary then treats its missing candidates as failures against the hardcoded 2,235 denominator while the job can still exit successfully.
- **Minimal fix:** Make the inner `bash -c` fail when vetting fails, and assert in the summary that each version produced exactly 2,235 unique rows before calculating rates.

### f6c583f3
- **Severity:** medium
- **File/line:** `scripts/analysis/final_oracle.sh`, diff lines 13–16
- **Failure:** If `fa_oracle.sh` or `heldout_oracle.sh` fails but the later scorecard stage succeeds, the loop’s final exit status is success, so the workflow can pass with an entire evaluation missing.
- **Minimal fix:** Accumulate stage failures and exit nonzero at the end, e.g. `status=0; ... || status=1; ...; exit $status`.

### 0a01c46d: no bugs found
Checked the CROWDSAP-scaled quarter-selection calculation, the legacy centroid fallback, the mirrored/uncalibrated sky-offset warning gate, and the two added tests.
