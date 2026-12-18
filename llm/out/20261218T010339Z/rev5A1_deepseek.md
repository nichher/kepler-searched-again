A_gapskip_searchcore.diff: no bugs found.

Verified correct:
- `kgs_skip_range` lower/upper bounds and integer ceil/floor arithmetic.
- `kgs_segments` ordering/clamping of disjoint skip ranges and empty keep segments.
- Kernel closed-segment parity handling (`a0`/`a1` assignment) and open-segment end-of-data test.
- `kgs_find_runs` ascending order and replacement logic.
- CPU test compares accumulators bit-for-bit and uses `-0.0`/zero samples.

A_vet_secmode.diff: no bugs found.

Verified correct:
- Default `scaled` mode reproduces the previous `sec_sig / sqrt(scale) >= 5` condition.
- `raw` and `tier` conditions match the stated semantics.
- `--sec-mode` CLI plumbing and `cfg` formatting for string values.
- `test_v25_sec_modes` assertions match the implemented thresholds.
