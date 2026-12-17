You are auditing code from nichher/kepler-tps-rewrite, an independent rerun of NASA's Kepler planet search (TPS) to find planets NASA missed. It contains: C and CUDA ports of NASA's MATLAB TPS (whitening, folding, gap filling), GPU search kernels, Python vetters that decide whether a periodic transit signal is a real planet on the target star, pilot searches (single transits, microlensing, self-lensing binaries, background stars from KBonus, K2, TESS cross-checks, Gaia, radial velocities), and shell scripts that rent cloud machines (Vast, RunPod, Vultr, Oracle) and run the jobs. A manifest at the top says which branch each file came from. Line numbers are prefixed.

Find REAL bugs only. For each finding give:
- severity: HIGH (wrong science result, wrong planet/false-positive verdict, silent data loss, wrong cost/billing, leaked secret, machine left running) / MED / LOW
- confidence: sure / likely / check
- file and line, quoting the code
- a concrete failure: inputs or situation -> what goes wrong
- the fix (one or two lines)

Look especially for: unit and time-system mix-ups (days/hours/minutes, BKJD/BJD/MJD, ppm/fraction), off-by-one and fencepost errors, wrong array axis or broadcast, NaN and masked data silently dropped or propagated, integer overflow or float precision in C/CUDA, race conditions and missing synchronisation in CUDA, uninitialised memory, out-of-bounds indexing, wrong sign, statistics done wrong (sigma, chi-square, p-values, Wilson intervals, MAD scaling), selection bias (dropping failures from denominators), leakage of injected truth into the detection, shell scripts that ignore errors (missing set -e / pipefail with pipes), scripts that could leave a paid cloud machine running or print a secret, and code that disagrees with its own comments.

Do NOT report style, naming, docstrings, refactors, performance unless it changes a result, or "consider adding validation". Do not invent behaviour of code that is not shown; if a finding depends on code outside this batch, mark it "check". If a file has no real bugs, do not mention it. Sort findings HIGH first. If there are none, answer exactly NONE. Be concise: at most about 1,500 words.
