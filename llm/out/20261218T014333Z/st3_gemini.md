### Verification Summary

The following components were reviewed and **verified correct**:

* **`st_search.py`**: Cadence alignment to fixed grid `CAD=0.0204336` d; segment splitting at gaps $> 0.75$ d; running median detrending (`WINDOW=3.0` d); box-mean evaluation across durations `DURS_H`; noise normalization using MAD scatter; candidate classification logic (`classify()`) requiring depth/duration consistency within factor 2, minimum 2-day separation, and secondary event suppression.
* **`st_feat.py`**: Engineering grid construction (`raw_grid()`); local linear baseline subtraction and z-score calculation (`_z()`) for centroids (`cen_z`), pointing (`pos_z`), and background (`bkg_z`); data quality flag masking; quarter phase computation (`qphase`).
* **`st_train.py`**: Injection generator sampling ($\log$-uniform depth $100\text{--}2000$ ppm, uniform duration $4\text{--}20$ h) with strict exclusion of known planet transits and glitch intervals; balanced sample weighting $w = N_1 / N_0$ for class 0; whole-star train/test splitting.
* **`st_oof.py`**: Out-of-fold cross-validation loop grouped by star KIC (`fold = dict(zip(kics, rng.permutation(len(kics)) % K))`), ensuring no data leakage from training stars to candidate scoring.

---

### Findings

#### 1. Mismatch between Training Event Selection (`nmax=8`) and Catalog Scan (`nmax=None`)
* **Severity**: High
* **File and Line Numbers**: `st_train.py` (lines 70, 72, 108) vs `st_scan.py` (line 55)
* **What goes wrong**: In `st_train.py`, `star_job()` calls `F.star_events(p, sig, gl)` for `real` and `flip` events without passing `nmax`, so it defaults to `nmax=8` (top 8 events per star by SES). However, for injected events (`kind='inj'`, line 108) and in `st_scan.py` (line 55), `nmax=None` is passed (returning all detected events).
  This creates two issues:
  1. **Feature distribution mismatch**: Features derived from the star's event list—specifically `ses_ratio2` and `n_close` (in `st_feat.py` lines 97–98)—are computed against at most 7 other events for `real`/`flip` training rows, but against all events on the star for `inj` rows and all `st_scan.py` rows. While `X(rows)` caps `n_close` at 7.0 (line 151), `ses_ratio2` is left uncapped and systematically differs between top-8 and full-event sets.
  2. **Sample selection bias**: Negative training examples (`flip` rows) never include events ranked $>8$ on a star even if their $\text{SES} \ge 5$, whereas `st_scan.py` processes every event with $\text{SES} \ge 5$.
* **Smallest fix**:
  In `st_train.py`, pass `nmax=None` when generating `real` and `flip` events:
  ```python
  70: tg, r, ev = F.star_events(p, sig, gl, nmax=None)
  72: tg2, r2, ev2 = F.star_events(p, sig, gl, invert=True, nmax=None)
  ```

---

#### 2. Binning Condition Discrepancy for Injected Transit Durations
* **Severity**: Medium
* **File and Line Numbers**: `st_oof.py` (line 74)
* **What goes wrong**: In `st_train.py` line 89, injected transit durations are sampled uniformly in $[4, 20]$ hours (`dur_h = float(rng.uniform(4, 20))`). In `st_oof.py` line 74, completeness performance is reported across duration bins using:
  `'4-8h' if u < 8 else '8-14h' if u < 17 else '17-20h'`
  Because the second threshold is set to `u < 17` instead of `u < 14`, injections with durations between 14.0 h and 17.0 h are incorrectly grouped into the `'8-14h'` reporting bin.
* **Smallest fix**:
  Change `u < 17` to `u < 14` (or add a `'14-17h'` bin):
  ```python
  74: for key in (dbin(d), 'box ' + dbin(0.9 * d), '4-8h' if u < 8 else '8-14h' if u < 14 else '14-20h',
  ```

---

#### 3. Inconsistent `nshare` Definition between `st_feat.py` and `st_train.py`
* **Severity**: Low
* **File and Line Numbers**: `st_feat.py` (lines 151–155) vs `st_train.py` (lines 182–195)
* **What goes wrong**: `st_feat.event_features()` calculates `nshare` as the *total count of events* across shared stars within $\pm 0.25$ d. Conversely, `st_train.add_nshare()` calculates `nshare` as the number of *distinct KICs (stars)* with an event within $\pm 0.25$ d. Although `st_train.py` and `st_oof.py` call `add_nshare()` to overwrite `r['nshare']` before model training/scoring, any standalone execution relying on `st_feat.py` features directly will use event counts rather than star counts.
* **Smallest fix**:
  Update `st_feat.py` to count unique star IDs when a KIC list is provided, matching `st_train.add_nshare()`:
  ```python
  152: k = len(set(shared_kic[lo:hi]) - {self_kic})
  ```
