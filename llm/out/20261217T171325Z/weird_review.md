1. **weird_features.py:55 — Kepler quality bit 512 (Discontinuity) is not excluded.**
Quote: `HARD = 1 | 2 | 4 | 8 | 32 | 64 | 128 | 256 | 1024 | 2048 | 4096 | 8192 | 16384 | 32768 | 65536`
Failure: SAP_QUALITY bit `512` is the standard Kepler `Discontinuity` flag, but `clean()` keeps it because `(q & HARD)==0`. Flux jumps at declared discontinuities survive and can create fake dips/brightenings, inflating `n_dip`, `dip_max`, `n_brt`, etc.
Fix: add `512` to `HARD`.
Severity: MED. Confidence: sure.

2. **weird_features.py:295 / weird_score.py:29 — event-count features are biased by observing length.**
Quote: `row[f'n_{nm}'] = len(ev)` and `FEATS = [... 'n_dip', ... 'n_brt', ...]`
Failure: a 4-year star has ~17× more cadences than a one-quarter star, so it accumulates more residual events above the fixed 5-s threshold. `n_dip` and `n_brt` therefore measure data quantity as much as astrophysics. The same issue affects `slow_brt`/`slow_dip` at lines 323–327, which take a maximum over quarters: more quarters gives a larger extreme by chance. The top of the rank/extreme score can be dominated by long-baseline stars.
Fix: normalize event counts by exposure (`n_good`/quarters), and use per-quarter event rates or expected-max/quantile statistics for slow features; include quarter count as a covariate or stratify.
Severity: HIGH. Confidence: sure/likely.

3. **weird_batch.py:41–44 — restart permanently skips stars that previously errored.**
Quote: `done.add(int(json.loads(l)['kic']))`
Failure: line 84 writes every processed row to `features.jsonl`, including `status:"error:..."` and `status:"short"`. On a restart, those KICs are added to `done`, so failed stars are never retried and are silently lost from the final sample. A transient worker/fetch error becomes permanent.
Fix: only add to `done` when `json.loads(l).get('status') == 'ok'`; either do not put non-ok rows in the resumable output or explicitly retry them. Also count non-ok rows dropped by `weird_score.py:50` (`if r.get('status') == 'ok'`).
Severity: MED/HIGH. Confidence: sure.

4. **weird_score.py:156–160 — glitch flags take precedence over known KOI/TCE labels.**
Quote:
```
elif shared[i] >= 0.5 or ramp or rb > 0.5 or pdc_only or early:
    cat = 'glitch?' + ...
elif koi.get(k) or k in tce:
    cat = 'known_signal'
```
Failure: a real DR25 KOI/TCE that happens to have `shared>=0.5`, a rolling-band fraction, a quarter ramp, a PDC-only event, or early Q0/Q1 events is labeled `glitch?...` before `known_signal`. Real transits/eclipses are hidden rather than reported with an annotation.
Fix: check `koi.get(k) or k in tce` before weak glitch flags, or keep `known_signal` as the category and append glitch flags as separate columns.
Severity: MED. Confidence: sure.

5. **weird_score.py:46, 115–116 — shared-event Poisson test is not scaled to 200k stars and `--shared-min` is unused.**
Quote: `ap.add_argument('--shared-min', type=int, default=0, help='0: chosen from the sample size')` and `lam = max(..., 0.05)`; `sh = poisson.sf(near - 1, lam) < 1e-3`
Failure: `a.shared_min` is never read. The per-event threshold is fixed at `p < 1e-3` regardless of sample size. At 200k stars, `lam` is O(N), so `near` must exceed local background by ~`3.1*sqrt(lam)`; a real shared event affecting a fixed number of stars becomes much less detectable than in the pilot, while the number of tests (up to ~10 events/star) grows 20×. The documented sample-size-dependent threshold is not implemented, so the label does not mean the same thing at 200k.
Fix: implement `--shared-min`/sample-size-aware threshold, control multiplicity over events or stars (FDR/Bonferroni or simulation at final N), and report the actual p-value/excess rather than a fixed binary threshold.
Severity: MED/HIGH. Confidence: likely/sure for unused argument; likely for statistical effect.

6. **weird_features.py:82–87 — empty cleaned light curve crashes instead of returning `short`.**
Quote: `for i in np.r_[0, gi + 1]: keep[(t >= t[i]) & ...]`
Failure: if all cadences are removed by `HARD`/NaN flux, `t` is empty; `t[i]` raises `IndexError`. `safe()` turns this into `status:"error"` rather than `short`, and the star is dropped.
Fix: return empty arrays immediately when `len(t)==0` before the gap-edge loop.
Severity: LOW/MED. Confidence: sure.
