### `llm/facts/rev2/vet_v25.diff`

- **Low** — `tools/analysis/vet_periodic.py`, line 248 (diff line 248): `math.expm1(x / tday)` raises `OverflowError: math range error` whenever `x / tday > 709.78`, which happens for any candidate with `P / dur > 88,730` (e.g., `P = 1000` d, `dur_h = 0.25` h gives `tday ≈ 30.2` K and `x / tday ≈ 734`).
  **Minimal fix:** guard the thermal ratio against overflow:
  ```python
  therm = math.expm1(x / 5800.0) / math.expm1(x / tday) if tday > 0 and x / tday < 700 else 0.0
  out['occ_max_frac'] = min(0.1, ra ** 2 + therm)
  ```

- **Verified correct:** `event_shifts`, `running_median`, the TTV-aware re-measured/clipped `chi2_p_ttv` and lag-1 Spearman `ttv_coh_p` logic, the `verdict()` occultation and TTV warning/legacy-row fallback rules, `tests/py/test_vet_v25.py`, and `.github/workflows/tests.yml`.

### `llm/facts/rev2/vq1_oracle.diff`

- `vq1_oracle.diff`: no bugs found. (Verified sharding, `VET_TRANSFORM=invert` and `\$PY`/`\$OUT`/`\$CACHE` environment propagation in `scripts/analysis/vq_oracle.sh`, Wilson intervals and metric aggregation in `scripts/analysis/vq_summary.py`, and `vet.conf`.)
