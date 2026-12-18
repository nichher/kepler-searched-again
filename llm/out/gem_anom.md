Here is the independent review of the provided analysis scripts (Dec 17, 2026 update).

---

### Verified Correct
- **`se_stage2.py` (Model fitting & shape discrimination):** Paczynski, FRED, and asymmetric Gaussian parameterizations, multi-start grid initialization, and bounds are properly configured. The residual excess $\chi^2$ test ($\chi^2_{\text{pac}} - \text{dof} < 0.03 \cdot \Delta\chi^2_{\text{det}}$) correctly evaluates model adequacy at high SNR.
- **`weird_score.py` (Score aggregation & tie breaking):** Normal score transformation, isolation forest ranking, extreme score root-sum-square combination, and secondary tie-breaking via `np.lexsort` operate as specified.
- **`se_stage3.py` (Quarterly baseline contrast):** Out-of-event 5–95th percentile range (`qrange`) cleanly isolates single-event amplitude from baseline stellar variability.

---

### Findings

#### 1. Secondary-Eclipse Significance Scaling Design Flaw (Critical)
**File:** `vet_periodic_v24.py` (secondary-eclipse significance calculation)  
**What goes wrong and when:**  
Dividing the secondary-eclipse significance by $\sqrt{\text{scale}}$ (where `scale` is the depth ratio or variance scaling factor) artificially deflates secondary eclipse detections. For a Gaia-confirmed eclipsing binary with raw secondary significance $S_{\text{raw}} = 7.2\sigma$ and scale factor $13.8$, the scaled significance becomes:
$$S_{\text{eff}} = \frac{7.2}{\sqrt{13.8}} \approx 1.94\sigma$$
Because $1.94\sigma < 3.0\sigma$, the vetting test declares the secondary eclipse statistically insignificant, causing a true eclipsing binary (EB) to pass as a planet candidate. 

Dividing by $\sqrt{\text{scale}}$ is a design flaw:
1. If noise whitening/red-noise scaling was already applied, dividing by $\sqrt{\text{scale}}$ penalizes noise twice.
2. If `scale` reflects primary-to-secondary depth ratio or transit duration ratio, eccentric EBs with deep primaries or narrow secondary eclipses get systematically downgraded, masking strong secondary signals.

**Fix:**  
Remove the $\sqrt{\text{scale}}$ division factor entirely. Evaluate secondary eclipse significance $S_{\text{sec}}$ directly from the whitened noise model using a matched filter over a 2D grid of secondary phases $t_{\text{sec}}$ and durations $W_{\text{sec}}$:
$$S_{\text{sec}} = \frac{d_{\text{sec}}}{\sigma_{\text{sec}}}$$
Flag any candidate as an EB if $S_{\text{sec}} \ge 3.5\sigma$ (or if $S_{\text{sec}} \ge 3.0\sigma$ with $d_{\text{sec}} / d_{\text{pri}} > 0.10$).

---

#### 2. `nshared` Counts Star's Own Multiple Events as Glitches (High)
**File:** `llm/facts/gem/se_stage1.py`, lines 22–24  
**What goes wrong and when:**  
`allt` contains all top-event times across all stars without recording star ownership. `nshared(t)` counts all events in $[t - 0.25, t + 0.25]$ in `allt` and subtracts 1:
```python
def nshared(t, w=0.25):
    return int(np.searchsorted(allt, t + w) - np.searchsorted(allt, t - w)) - 1
```
If a star has two distinct events of its own within 0.25 d (e.g. a double-peaked event or closely spaced activity), `nshared` counts the star's *own* second event as an external matching star ($k = 1$). In quiet regions where background rate $\lambda < 10^{-3}$, `poisson.sf(0, lam) < 1e-3` triggers, silently discarding valid astronomical signals as instrument glitches.

**Fix:**  
Track target KIC IDs alongside event times and count unique *other* stars (matching the logic in `weird_score.py` line 195):
```python
allev = [(e[0], r['kic']) for r in rows for nm in ('dip', 'brt') for e in toks(r[f'{nm}_top'])]
allev.sort(key=lambda x: x[0])
allt = np.array([x[0] for x in allev])
allkic = np.array([x[1] for x in allev])

def nshared(t, kic, w=0.25):
    lo = np.searchsorted(allt, t - w)
    hi = np.searchsorted(allt, t + w)
    return len(set(allkic[lo:hi]) - {kic})
```

---

#### 3. Overlapping Mask Intervals Break Binary Search in `in_mask` (Medium)
**File:** `llm/facts/gem/weird_score.py`, lines 78–79  
**What goes wrong and when:**  
`in_mask(t)` binary-searches `starts` with `side='right'` and checks if `t <= ends[k]`. If `a.mask` contains overlapping or nested intervals (e.g. interval A: [100, 200] and interval B: [105, 110]), `starts = [100, 105]` and `ends = [200, 110]`. For $t = 115$, `searchsorted` returns index $k=1$. The code checks $115 \le \text{ends}[1] = 110$ (False) and returns `False`, failing to mask events occurring in $[110, 200]$.

**Fix:**  
Merge overlapping/adjacent intervals when reading `a.mask`:
```python
    if a.mask:
        raw = sorted((float(m['start_bkjd']), float(m['end_bkjd'])) for m in csv.DictReader(open(a.mask)))
        for s, e in raw:
            if ivals and s <= ivals[-1][1]:
                ivals[-1] = (ivals[-1][0], max(ivals[-1][1], e))
            else:
                ivals.append((s, e))
```

---

#### 4. Unconditional `break` in Data-Quantity Bin Merging Loop (Medium)
**File:** `llm/facts/gem/weird_score.py`, lines 131–135  
**What goes wrong and when:**  
The loop intended to merge small reference bins upward contains an unconditional `break` at line 135:
```python
    for k in range(len(edges) - 1):               # a too-small lowest bin merges upward
        if 0 < np.sum((b == k) & isref) < a.minbin:
            up = b[b > k]
            if len(up): b[b == k] = up.min()
        break
```
The loop terminates after checking $k=0$. If bin $k=0$ has 0 reference stars (`np.sum((b == 0) & isref) == 0`), the `if` condition is False, so bin 0 is not merged upward. Later at line 141, `rv = np.sort(X[mr, j])` yields an empty array (`len(rv) == 0`), causing line 146 (`xv > rv[-1]`) to crash with `IndexError: index -1 is out of bounds for axis 0 with size 0`.

**Fix:**  
Remove the unconditional `break` and check all bins $k$ for zero or insufficient reference stars:
```python
    for k in range(len(edges) - 1):
        if np.sum((b == k) & isref) < a.minbin:
            up = b[(b > k) & isref]
            if len(up):
                b[b == k] = up.min()
```

---

#### 5. Unhandled Empty Selection Output in Stage 1 Script (Low)
**File:** `llm/facts/gem/se_stage1.py`, line 69  
**What goes wrong and when:**  
If no candidates pass stage 1 cuts (`sel = []`), `sel[0].keys()` raises `IndexError: list index out of range`, failing the execution.

**Fix:**  
Define explicit field names for the CSV DictWriter:
```python
    fields = ['kic', 't', 'sig', 'dur', 'd2', 'n', 'sap', 'edge', 'noise_ppm', 'n_good', 'nshared']
    with open(f'{outp}_{nm}.csv', 'w', newline='') as fo:
        w = csv.DictWriter(fo, fieldnames=fields)
        w.writeheader()
        if sel:
            w.writerows(sel)
```
