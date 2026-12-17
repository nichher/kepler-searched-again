- `4bda30be`: no bugs found (verified `EXTRA_Q` export in `.github/workflows/vast.yml`, query interpolation in `scripts/vast_bench.sh`, and `vast.conf` parameters).

- `30dc6244_merge`:
  - **Low** — `tests/py/test_vet_kbonus_cuts.py:55-86` (and `.github/workflows/tests.yml:10`): `test_vet_kbonus_cuts.py` is registered in the `pytest` invocation in CI but defines no `test_*` functions (all assertions run at module import), so running `python3 -m pytest tests/py/test_vet_kbonus_cuts.py` directly exits with code 5 (`no tests ran`) even when every assertion passes.
  - **Minimal fix**: Wrap lines 55–86 in `def test_vet_kbonus_cuts():` (or run the file with `python3` like `test_kbonus_invert.py` on the next line).
  - Verified correct: the three `--kbonus`-only cuts in `tools/analysis/vet_periodic.py:96,112-115,121-123` (NaN handling, non-overlap with `snr-clipped` and `secondary`, and isolation from non-kbonus runs).

- `23e3f948`: no bugs found (verified shard partitioning, `VET_TRANSFORM`/`F`/`V` environment propagation into `xargs ... bash -c`, and Wilson CI/summary aggregation in `scripts/analysis/fa_oracle.sh`, plus `vet.conf`).

- `f6c583f3`: no bugs found (verified `scripts/analysis/final_oracle.sh`, seed bump in `scripts/analysis/scorecard_oracle.sh`, `vet.conf`, and the `tools/analysis/vet_periodic.py` changes matching `0a01c46d`).

- `0a01c46d`: no bugs found (verified CROWDSAP-scaled SNR quarter selection in `centroid_on_sky`, uncalibrated mirrored `centroid-sky-offset` warning logic, legacy-row detector-frame fallback in `verdict`, and the two new unit tests in `tests/py/test_vet_v24.py`). *(Note: if any caller writes a pre-2.4 row back with `csv.DictWriter` using the input CSV's `fieldnames` and default `extrasaction='raise'`, mutating `o` with new keys `cen_sig_det`/`cen_offset_pix_det` at `vet_periodic.py:80` would raise `ValueError`; testing `--legacy-rows` end-to-end on a pre-2.4 CSV would settle whether the writer uses fixed v2.4 columns or input fieldnames.)*
