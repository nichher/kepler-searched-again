Here are the real bugs found in `pilot_summary.py` listed by severity.

---

### 1. High Severity: Narrow BKJD Epoch Window (100–1600) Discards Valid Epochs, Misclassifying New Signals as Leaks

* **Line Numbers:** 59–60
* **Problem:**
  Line 60 invalidates any epoch outside BKJD 100–1600 (`if not 100.0 <= e <= 1600.0: e = float('nan')`).
  However, valid reference transit epochs $T_0$ in known catalogs (KOI, Kirk EBs, ground discoveries) can be defined outside this window:
  - $T_0 < 100$ BKJD (e.g., $T_0 = 50.0$ BKJD in Q0/early Q1, or pre-Kepler ground discoveries like HAT-P-7b at BKJD $-133$).
  - $T_0 > 1600$ BKJD (e.g., late Q17, K2, or TESS follow-up epochs).

  Because phase folding `((d['E'] - E) / base) % 1.0` is periodic in period $P$, any valid reference epoch $T_0$ produces exact phases when folded. Discarding a valid epoch like $e = 50.0$ BKJD sets `E = nan`. In `leak_match`, `math.isfinite(E)` becomes `False`, so it matches on **period alone** and tags the match as `epoch-unknown`.

  **Consequence:** A **new** background detection at period $P$ whose epoch does *not* match $T_0 = 50.0$ (e.g., phase 0.5 away) is wrongly matched on period alone and classified as a `leak` instead of `new`.

* **Concrete Input:**
  - Known signal CSV: `KOI,1000005,K5.01,CANDIDATE,5.0,50.0,3.0` ($T_0 = 50.0$ BKJD, period 5.0 d).
  - Detection: source near KIC 1000005 with period 5.0 d, epoch MJD 55003.0 (BKJD 170.5, phase 0.1 off from $50.0 + 5k = 170.0$).
  - **Current output:** `class` = `leak`, `leak_match` = `KOI:K5.01:CANDIDATE:kic1000005:epoch-unknown`.
  - **Expected output:** `class` = `new`, `known_period_only` = `KOI:K5.01:CANDIDATE:kic1000005`.

* **Fix:**
  Allow valid BKJD epochs across a wider astronomical range (e.g., $-2000$ to $5000$ BKJD) while filtering out corrupted values (like $|e| > 10000$).
  ```python
  if e > 2.4e6: e -= 2454833.0
  if not -2000.0 <= e <= 5000.0: e = float('nan'); n_bad_epoch += 1
  ```

---

### 2. Medium Severity: MJD Epochs in Known Signal File Are Not Converted to BKJD

* **Line Numbers:** 59–61
* **Problem:**
  Line 59 checks `if e > 2.4e6: e -= 2454833.0` to convert full BJD. If `epoch_bkjd` in `all_known_signals.csv` contains an MJD timestamp (e.g. `55003.0`), `e > 2.4e6` is `False`. Line 60 then rejects `55003.0` because it is outside `100..1600`, setting `e = float('nan')`. Even if line 60 were relaxed, line 61 would add `BKJD_TO_MJD` (54832.5) to an unconverted MJD epoch, producing an erroneous MJD of `109835.5`.

* **Concrete Input:**
  - Known signal CSV: `KOI,1000006,K6.01,CANDIDATE,5.0,55003.0,3.0` (epoch given as MJD 55003.0).
  - Detection: period 5.0 d, epoch MJD 55003.0.
  - **Current output:** epoch set to `nan`, matched as `epoch-unknown`.
  - **Expected output:** converted to BKJD 170.5, stored as MJD 55003.0, and matched precisely on epoch.

* **Fix:**
  Convert MJD ($e > 40000$) to BKJD before checking validity:
  ```python
  if e > 2.4e6: e -= 2454833.0
  elif e > 40000.0: e -= BKJD_TO_MJD
  ```

---

### 3. Low Severity: `epoch-unknown` Entry Prevents Matching Valid Epoch in `leak_match`

* **Line Numbers:** 84–93
* **Problem:**
  If `known[k]` contains multiple entries at the same period (e.g. an EB catalog entry with missing/`nan` epoch and a KOI entry with a valid epoch), and the `nan` epoch entry appears first in `known[k]`, line 84 immediately returns `...:epoch-unknown` on the first iteration without checking the second entry that has a valid, matching epoch.

* **Concrete Input:**
  - `known[1000007]` has two entries: `(5.0, nan, ...)` followed by `(5.0, 55003.0, ...)`.
  - Detection: period 5.0 d, epoch MJD 55003.0.
  - **Current output:** returns `...:epoch-unknown`.
  - **Expected output:** returns exact leak match `...:kic1000007`.

* **Fix:**
  Check entries with valid finite epochs before falling back to `epoch-unknown`:
  ```python
  def leak_match(d, kics):
      for k in kics:
          matches = [m for m in known.get(k, ()) if pmatch(d['P'], m[0])]
          # Try precise epoch match first
          for (P, E, dur, lab, srcn, disp) in matches:
              if math.isfinite(E):
                  tol = max(2 * (d['dur'] if math.isfinite(d['dur']) else 0) / 24, 0.1)
                  base = min(d['P'], P)
                  ph = ((d['E'] - E) / base) % 1.0
                  if min(ph, 1 - ph) * base < tol:
                      return f'{lab}:{srcn}:{disp}:kic{k}' + (':self' if k == kics[0] and k else '')
          # Fall back to epoch-unknown match if epoch is invalid
          for (P, E, dur, lab, srcn, disp) in matches:
              if not math.isfinite(E):
                  return f'{lab}:{srcn}:{disp}:kic{k}:epoch-unknown' + (':self' if k == kics[0] and k else '')
      return ''
  ```
