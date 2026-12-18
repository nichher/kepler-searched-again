## Findings (severity-ranked)

### 1. CRITICAL — Injections do not modify SAP, so `sap_pdc` is trained with the wrong sign/meaning for real transits
**Files/lines:** `st_train.py:68, 75, 101-105`; `st_feat.py:120-123` (and `raw_grid` `st_feat.py:46-55`).

**What goes wrong:** `g = F.raw_grid(p)` is built from the original file. The injection is applied only inside `S.prepare()` to the PDC flux. `_rows(..., g, ...)` then computes `event_features` for injected positives using the **un-injected SAP**. Thus:
- For a real transit, both SAP and PDC contain the dip → `sz` and `pz` have the same sign/large magnitude → `sap_pdc ≈ +1` (or, because of finding 8, an SNR ratio near some positive value).
- For an injected positive, only PDC contains the dip; SAP is local noise → `sap_pdc ≈ 0` or noisy/negative.

The classifier is trained with injections as label 1, so it learns that low/zero `sap_pdc` is transit-like. A clean real transit that appears in SAP as well as PDC will therefore look like the glitch/flip side of the training boundary. This directly creates a systematic “real transit scored as glitch” failure.

**Smallest fix:** For `inj` rows, build a copy of `g` in which `sapn` (and any other flux-like channel that a real transit must affect) is multiplied by the same `inject(tg)` on the grid, then pass that copy to `_rows`/`event_features`. Do not modify centroid/background/pointing, which should not respond to a real transit. At minimum, exclude `sap_pdc` from training until injections are applied consistently to SAP.

---

### 2. HIGH — `star_candidates` ignores the second/third-event rules, inflating real-vs-flip candidate counts
**File/lines:** `st_train.py:143-162`.

**What goes wrong:** The docstring says a single requires the next event’s SES `< sec × best`, and a double requires no strong third event. The implementation never uses `sec` and never checks a third event:
- If the best two scores are `0.99` and `0.95` and their depths differ by >2, the double test fails, but the code still reports a **single**, even though `0.95 > 0.75 × 0.99`. `st_search.classify` would reject this.
- A double can be reported even when a third event is nearly as strong as the second.

**Smallest fix:** After the double block, require `len(lst) == 1 or lst[1][0] < sec * s1` before emitting a single. For the double branch, require `len(lst) < 3 or lst[2][0] < sec * s2`. Decide explicitly whether `sec` applies to classifier score or `ses`, and document it.

---

### 3. HIGH — `st_ttv.link` tests only three periods and returns the first allowed one, not the best; misses valid double periods
**File/lines:** `st_ttv.py:89-98`.

**What goes wrong:** For each candidate `p2`, only `p2*(1-tol)`, `p2`, and `p2*(1+tol)` are tested, and the loop breaks on the first allowed value.
- For a double with separation `s`, the physically allowed periods are `p = s/n` for integer `n`. Example: `s = 400 d`, `p2 = 105 d`, `n = 4` gives `p = 100 d`, which is within 10% of `p2`, but none of `94.5, 105, 115.5` passes `double_allowed`; the link is missed.
- If `p2*(1-tol)` is allowed but `p2` itself is also allowed, the code returns the endpoint with 10% mismatch instead of the exact `p2`.

**Smallest fix:** For doubles, enumerate `n` over the range implied by `[p2(1-tol), p2(1+tol)]`, form `p = sep/n`, and test those actual periods. For singles, evaluate all candidate periods/intervals and select the allowed `p` with minimum `|p/p2 - 1|`; at minimum test `p2` first and do not `break` before comparing endpoints.

---

### 4. MEDIUM/HIGH — Coverage test uses a fixed 0.25 d half-window independent of transit duration
**File/lines:** `st_ttv.py:43-60, 63-77`.

**What goes wrong:** `coverage(..., half_w=0.25)` and `double_allowed` treat another predicted epoch as “on data” only if a quality-0 cadence lies within ±0.25 d of its center. For a 20 h transit the half-duration is `20/48 = 0.417 d`; an epoch 0.3 d from a data edge overlaps real data, but the code classifies it as lying in a gap and may allow an inconsistent period. The same issue applies to `double_allowed`.

**Smallest fix:** Pass the actual transit half-duration, e.g. `half_w = max(0.25, dur_h/48 + CAD)`, into both `coverage` and `double_allowed`.

---

### 5. MEDIUM — Feature box width is not the same as the detection box width
**File/lines:** `st_feat.py:88-90` vs `st_search.py:127-128`.

**What goes wrong:** `events()` uses full box length `m = round(dur_h/24/CAD)` and reports `ctr = j + m//2`. `event_features()` recomputes `h = round(dur_h/48/CAD)` and uses a `2h+1` window. These differ by 1–2 cadences. Example: for `dur_h = 4.5`, search uses `m = 9` (half-width 4) while features use `h = 5` (11 cadences); for `10.5`, search `m = 21` vs feature `h = 11` (23 cadences). Even when `m` is even, `ctr = j + m//2` is half a cadence from the true box center while the feature window is centered on the integer cadence. Shape features (`step_z`, `asym_z`, `uv_ratio`, `_z`) are therefore measured over a wider/offset window than the event found.

**Smallest fix:** Store the actual half-width `h` (or `m`) and center in the event dictionary in `events()` and use those in `event_features()` instead of recomputing from rounded `dur_h`.

---

### 6. MEDIUM — Injection completeness can count one injected transit twice
**File/lines:** `st_train.py:103-107, 213-220`.

**What goes wrong:** The hit test keeps any event within `max(0.5, dd)` days of an injected time, and completeness is `sum(hit[iid]) >= ntr`. For `ntr = 2`, two distinct detected events within that window around **one** of the two injected times (possible because `MERGE = 0.5 d` but the hit window can be up to `dd = 0.83 d`) can satisfy `sum >= 2` while the other injected transit is missed. For `ntr = 1`, duplicate rows near one injection also trivially satisfy the count.

**Smallest fix:** Store the individual injected transit times with each `inj_id`, and require at least one matched row for each injected time (one-to-one matching or distinct clusters around each `c`). Do not count raw row multiplicity.

---

### 7. MEDIUM — Catalogue scan silently drops SES ≥ 5 events beyond the top 8
**File/lines:** `st_scan.py:55-59`, `st_feat.py:159-162`.

**What goes wrong:** `star_events()` returns `ev[:nmax]` with default `nmax = 8`. `st_scan.job` then applies `if e['ses'] < 5: continue`. If a star has 9 events with `SES >= 5`, the ninth is never seen, contradicting the docstring “for every event with SES >= 5”. The same truncation can hide a lower-SES injected event in training and count it as missed.

**Smallest fix:** In `st_scan`, call `star_events(..., nmax=None)` or filter `SES >= 5` before truncation. In training, either use a larger `nmax` or explicitly include injected-window events before slicing.

---

### 8. MEDIUM — `sap_pdc` is an SNR-z ratio, not a SAP/PDC depth ratio
**File/lines:** `st_feat.py:120-123`.

**What goes wrong:** `_z` returns `in-event mean residual / (MAD/sqrt(N_in))`, i.e. a z-score. `f['sap_pdc'] = sz / pz` is therefore `(depth_SAP/σ_SAP)/(depth_PDC/σ_PDC)`, not `depth_SAP/depth_PDC`. Example: identical 1000 ppm depths with SAP scatter 100 ppm and PDC scatter 50 ppm give ratio ≈ 0.5, not 1. The classifier feature is confounded by the different local noise in SAP and PDC, even after fixing finding 1.

**Smallest fix:** Have `_z` also return the fitted mean residual `m`, and compute `sap_pdc = m_sap / m_pdc` (with the same sign convention) if a depth ratio is intended; otherwise rename/document the feature as an SNR ratio.

---

### 9. LOW/MEDIUM — `flag_t` is not sorted, so `gap_d` is wrong for any unsorted NPZ
**File/lines:** `st_feat.py:58-62, 137-140`.

**What goes wrong:** `tt` is sorted via `o = np.argsort(t[ok])`, but `g['flag_t'] = t[allok]` and `g['flag_q'] = q[allok]` use the original order. `gap_d` does `np.diff(ft)`, which is only meaningful if `ft` is sorted. `fetch2.py` currently concatenates quarters in sorted key order, so this is latent for normal inputs, but `raw_grid` itself does not guarantee it.

**Smallest fix:** Sort the flag arrays: `oa = np.argsort(t[allok]); g['flag_t'] = t[allok][oa]; g['flag_q'] = q[allok][oa]`.

---

### 10. LOW — Workflow masks command failure in the `timeout | tail` pipelines
**File/lines:** `st-run.yml:80-84`.

**What goes wrong:** Without `set -o pipefail`, `timeout ... | tail -2 || echo "exit $?"` checks `tail`’s status, not `timeout`’s. A timed-out `st_train.py`/`st_scan.py` can therefore produce no “exit” line and the step still proceeds as if successful, uploading partial output. The archive/encryption is intentional, but the failure status is silently lost.

**Smallest fix:** Add `set -o pipefail` to the run step, or capture `${PIPESTATUS[0]}` explicitly and log it.

---

## Verified correct / checked

- **Grid alignment:** `prepare()` and `raw_grid()` both select finite quality-0 PDC cadences, sort by time, use the same `t[0]` and `S.CAD`, so the event center index `ctr = round((e['t'] - tg[0])/CAD)` is aligned with the event grid. The problem is the feature half-width, not the center grid.
- **Masking:** `mask_known` computes the nearest transit phase correctly and uses the duration/2 + TTV pad; glitch masking uses the same `±0.25 d` in `prepare` and in the glitch-event selection.
- **Flip control symmetry:** In `star_job`, real and flip calls pass the same known-signal and glitch masks, same `nmax`, and the same `_rows`/`event_features` path. The flip table is not accidentally built from a different event-density rule. The SAP-injection mismatch is separate.
- **Star-level split:** `fit_stage` splits by `kic` before forming train/test; the same star’s real/flip/glitch/inj rows stay on one side. `real` rows (label `-1`) are excluded from training. No same-star train/test leakage found.
- **TTV resonance algebra:** `P2 = j / ((j-1)/P1 ± 1/Pttv)` is algebraically equivalent to `1/Pttv = |j/P2 - (j-1)/P1|`, and the `P2 > 1.05 P1` and positive-denominator checks are consistent with an outer first-order perturber.
- **Double coverage logic:** `double_allowed` correctly skips the two observed epochs `m = 0, n` and checks all other integer epochs inside the data span.
- **Units:** `dur_h/24` is used for days in search/features; injection depth is a fraction `*1e-6` and reported in ppm; `pmin_dur` uses 13 h and 365.25 d and defaults missing density to 1.41 g/cc.
- **Fetch/atomicity:** `fetch2` checks `KEPLERID`, sorts quarter keys, and writes via a temporary file plus `os.replace`.

**Not fully checkable from the listing:** the exact `trap()` return convention (`st_inject.py` not shown) — assumed multiplicative around 1; and the actual Holczer CSV column names (`kic`, `p1`, `pttv`) and stellar-catalog `dens` column. A small unit test with one known Holczer row and one known Kepler stellar row would settle those.
