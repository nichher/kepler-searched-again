## Findings

### 1. `tools/analysis/tess_check.py:248-250` — `ntr_cov` ignores gaps and over-counts covered transits when phase is unknown

```python
        # transits covered at any phase: distinct cycles with data, scaled by duty cycle of the window
        cyc = np.unique(np.floor((t - t.min()) / P))
        res['ntr_cov'] = int(ntr) if res['phase_known'] else int(len(cyc))
```

**Severity:** MED · **Confidence:** likely

**Failure:** In the `phase_known=False` branch (common — the Kepler→TESS period error makes `drift > 0.5·dur` for most long-baseline candidates) `ntr_cov` is just the number of cycle indices spanned by the TESS array: `len(cyc) = floor((t.max()-t.min())/P)+1`. It never checks whether any cadence actually falls at the transit phase, and ignores sector/orbit gaps — the code does not perform the "scaled by duty cycle" step its own comment claims. Example: a candidate with P≈15 d in one 27-d TESS sector gives `len(cyc)=2` even though one (or both) predicted transit times land in the TESS orbit gap, so the true coverage is 0–1 transits. `check()` then skips the `ntr_cov < 2` "TESS-silent" return, finds no dip at any searched phase, and `label()` returns **`TESS-contradicts`** instead of `TESS-silent` — a real planet can be reported as contradicted simply because its transits fell in gaps. (The `phase_known=True` path correctly uses `ntr` from `box_depth`, which counts only cycles with in-transit points.)

**Fix:** Count transits that actually have supporting cadences, e.g.
`ncov = sum(1 for k in np.unique(np.round((t - tc)/P)) if np.any(np.abs(t - (tc + k*P)) < dur_d/2))` (or use `ntr` from the `scan` result's matched `box_depth`), and use `min(int(ntr), ...)`/that count in the `else` branch.

---

### 2. `tools/analysis/tess_check.py:236-237` — depth re-diluted for flux products that already apply crowding correction

```python
        if src != 'SPOC' and src != 'TESS-SPOC':
            depth = depth / (1 + max(_finite(contra), 0)); res['depth_exp'] = depth
```

**Severity:** MED · **Confidence:** check

**Failure:** This divides the Kepler depth by `(1+contam)` for every non-SPOC/non-TESS-SPOC author, i.e. QLP, GSFC-ELEANOR-LITE and TGLC. QLP (and modern TESS-SPOC-style FFI products) already include a CROWDSAP crowding correction, so for such curves the depth is divided a second time. With a typical `contratio` of ~0.5–1, `depth_exp` is biased low by ~33–50 %; the "1/3–3× expected depth" test then flags real transits as "too deep" (`TESS-unclear`) or, worse, a genuine shallow dip gets compared against a too-small expected depth and accepted. Whether QLP/ELEANOR need dilution depends on version, so verify per author before shipping; at minimum the QLP product should not be re-diluted.

**Fix:** Only divide depth for authors/products that are not already crowding-corrected (or read the product's applied `CROWDSAP`); keep `depth_exp = depth` for QLP.

---

No other real bugs found in this batch (slb_shape.py and stellar_density.py logic, unit conversions, and BKJD/MJD handling check out).
