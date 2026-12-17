{{COMMON}}

You are reviewing a batch of recent changes (unified diffs, one file per feature branch) to a Kepler DR25 transit-search rerun (Python vetter, analysis tools, bash runner scripts, GitHub Actions workflows that rent GPU machines).

For each diff, report only REAL bugs: wrong results, crashes, silent data loss, wrong statistics, shell quoting/variable-export errors, misconfigured paid-machine selection, or tests that cannot fail. Ignore style, naming, docs and hypothetical future misuse.

For each finding give: diff file name, file, line (diff context), severity (high/medium/low), a one-sentence failure scenario with concrete inputs, and a minimal fix. If a commit looks correct, say "<hash>: no bugs found". Be concise; do not restate the code.
