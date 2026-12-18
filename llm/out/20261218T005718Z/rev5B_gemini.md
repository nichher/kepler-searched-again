Here is the review of the five feature branch diffs.

---

### `llm/facts/rev5/B_anom.diff`
**Verified correct.**
Checked interval sorting and merging in `weird_score.py` and neighbor event matching in `stage1.py`.

---

### `llm/facts/rev5/B_cbp.diff`
- **File:** `tools/analysis/cbp/cbp_qats.py`
- **Line:** 594
- **Severity:** Medium
- **Scenario:** Running `cbp_qats.py` on an `EVENTS.csv` dataset where no events survive the filtering criteria leaves `out` empty, causing `out[0].keys()` to crash with `IndexError: list index out of range`.
- **Fix:**
```python
w = csv.DictWriter(fo, fieldnames=list(out[0].keys()) if out else ['kic'])
```

---

### `llm/facts/rev5/B_roman.diff`
**Verified correct.**
Checked parquet catalog reading, S3 byte-range header extraction, KD-tree catalog cross-matching, ensemble zero-point normalization, and footprint polygon containment.

---

### `llm/facts/rev5/B_second_vetter.diff`
- **File:** `tools/analysis/second_vetter.py`
- **Line:** 43 (called from line 95)
- **Severity:** High
- **Scenario:** Running `python3 second_vetter.py score --metrics M.csv --views V.csv --model model.pkl --out scores.csv` crashes with `KeyError: '_k'` inside `features()` at `vv = v.reindex(m['_k'])` because `score()` does not attach the `_k` column to `m` via `unique_by_key(m, 'metrics')` as `train()` does.
- **Fix:** In `score(a)`:
```python
m = unique_by_key(m, 'metrics')
```

---

### `llm/facts/rev5/B_single_transit.diff`
**Verified correct.**
Checked GitHub Actions workflow sharding and artifact encryption, S3 light-curve fetcher, engineering feature extraction, injection generation, classifier training pipeline, and TTV perturber period linker.
