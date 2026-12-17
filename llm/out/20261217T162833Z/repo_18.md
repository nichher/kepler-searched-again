**HIGH — `tools/gaia/gaia_fetch.py:72-80` — chunk failures silently produce partial tables**
```python
r = gaia(...)
if r is None:
    failed += 1
...
if parts:
    return pd.concat(parts, ignore_index=True)
return None if failed else pd.DataFrame()
```
Concrete: with >400 IDs, one 400-ID chunk can fail after retries while other chunks succeed. `by_ids` returns only the successful chunks; `save()` then writes a partial CSV with no per-ID failure marker. Downstream `gaia_wobble.py` treats missing DR4 neighbourhood/DR4-source/NSS rows as “no entry”, so `f_ruwe4`, `f_nss4`, etc. can become false for stars whose queries actually failed.  
Fix: if `failed`, raise or return `(df, failed_ids)` and make analysis abort/mark those stars unknown.

**MED — `tools/gaia/gaia_fetch.py:121-126` — failed cones are dropped from the analysis population**
```python
bad = [r[0] for r, t in zip(rows, res) if t is None]
...
frames = [t.to_pandas() for t in res if t is not None and len(t)]
```
Concrete: if a KIC cone query times out/fails, that KIC is simply absent from `dr3_cone4.csv`; `gaia_wobble.py` later marks it unmatched and excludes it from matched denominators. If failures correlate with sky density/brightness, group rates are biased.  
Fix: abort on any `bad`, or write explicit `fetch_failed` rows/IDs and keep them as unknown rather than unmatched.

**MED — `tools/gaia/gaia_wobble.py:98-104` — DR3 NSS solution-type column is not selected, crashing on any NSS row**
```python
d = d[['source_id'] + [c for c in ('solution_type', 'period', 'significance', 'eccentricity') if c in d]]
...
lambda g: '; '.join(f"{r.solution_type}" + ...)
```
Concrete: Gaia DR3 NSS tables use `nss_solution_type`, not `solution_type`. If any table has rows, concat has no `solution_type` column and `r.solution_type` raises `AttributeError`, aborting the wobble scoring. The DR4 block has the same hard-coded name.  
Fix: include/use `nss_solution_type` (or rename it to `solution_type`) and guard `getattr(r, 'solution_type', getattr(r, 'nss_solution_type', ''))`.

**MED — `tools/export_tps.py:121-126, 156-159` — clipping can delete a newly injected single-cadence transit that was assumed valid when setting the MES depth**
```python
_valid &= ~clip_single(flux, cadgap, _Kc)
...
_bad = clip_single(flux, cadgap, _K)
flux[_bad] = np.nan
```
Concrete: with `KR_INJECT_RANDOM=1`, `P=0.2 d` and the impact-parameter draw near `0.3`, line 112 gives `dur ≈ 0.32 h`, below the 29.4-min cadence; if the injected dip hits one cadence, `KR_CLIP_SINGLE>0` flags it as a single-cadence outlier and sets it to NaN. For `KR_INJ_MES`, the depth was computed using `_valid` from the noise-only flux, so the actual recovered MES is not the requested target.  
Fix: exclude injected in-transit cadences from `clip_single`, or enforce durations ≥2 cadences for random injections; compute `_valid` on the post-injection/clipped mask.

**LOW — `tools/gaia/gaia_wobble.py:161` — `f_any` omits `f_aen`**
```python
b['f_any'] = b[[c for c in ('f_ruwe', 'f_ruwe4', 'f_ipd', 'f_nss3', 'f_nss4', 'f_rvvar') if c in b]].any(axis=1)
```
Concrete: a star with `astrometric_excess_noise_sig > 2` (`f_aen=True`) but no other flag has `f_any=False`; the reported “any flag” rate undercounts these stars.  
Fix: add `'f_aen'` to the `f_any` list (and explicitly decide whether `f_nb` should be included).

**LOW — `tools/fold_star.cu:99-103` — `min_mes` initialized to zero instead of +infinity**
```c
float minm = 0;
for (...) {
  if (mn[i] < minm) minm = mn[i];
```
Concrete: if every trial period has a positive minimum MES, the printed `min_mes` is wrongly `0` rather than the actual minimum.  
Fix: initialize `minm = INFINITY` (or `mn[0]`).

**LOW — `tools/followup/tls_bench.py:72` — failed backend timing uses stale `t0`**
```python
dt = time.perf_counter() - t0 if "t0" in dir() else 0
```
Concrete: after any earlier successful iteration, `t0` exists in the function scope; if `tls.transitleastsquares(...)` raises before the new `t0` assignment at line 64, the error row records the elapsed time since the previous star/backend instead of the failure time.  
Fix: set `t0 = time.perf_counter()` before constructing the TLS model, or reset `t0 = None` at the top of the loop.
