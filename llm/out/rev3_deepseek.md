# Review findings

## llm/facts/rev3/anom_v2.diff

**1. [medium] `tools/analysis/single_event/stage1.py` — diff line 270**
`w = csv.DictWriter(fo, fieldnames=list(sel[0].keys()))` crashes with `IndexError` when a sign has no surviving candidates (e.g. run on a small features CSV where the `dip` selection is empty after the `>=8σ / mask / single` cuts). The `brt` file writes fine, then the `dip` iteration throws before the CSV is created. Minimal fix: pass a fixed field list (`['kic','t','sig','dur','d2','n','sap','edge','noise_ppm','n_good','nshared']`) instead of `sel[0]`.

**2. [low] `tools/analysis/single_event/inject.py` — diff line 121**
Same failure mode: `w = csv.DictWriter(fo, fieldnames=list(out[0]))` raises `IndexError` when no `*.npz` passes the `ok.sum() < 2500` / `status=='ok'` filter, so `out` is empty after a long run. Minimal fix: fixed fieldnames, or guard `if not out: ...`.

**3. [medium] `tools/analysis/weird_score.py` — diff lines 500–504 and 519–521**
The second merge loop only executes for `k=0` (`break` at the end) and guards with `0 < np.sum(...) < a.minbin`. If the lowest `n_good` bin contains **zero** reference stars (e.g. `--clean-ref` marks every star in the shortest bin `glitch`, or a single known KOI has tiny `n_good` below all reference stars), bin 0 is left in `b` but `mr.sum()==0`. Then in the per-bin `Z` loop `rv` is empty and `xv > rv[-1]` raises `IndexError`, killing the whole ranking run. Minimal fix: change to `if np.sum((b==k)&isref) < a.minbin:` and merge upward when `up` is non-empty; additionally guard `if mr.sum()==0: continue` in the Z loop.

**4. [medium] `tools/analysis/single_event/qfetch.py` — diff line 165**
`if os.path.exists(out): return kic, 'cached'` keys the cache only on `kic`. If `LIST.csv` has the same star at two different times in different quarters (e.g. a star selected in both `stage1_brt` and `stage1_dip`), the second row silently reuses the first quarter's file and never downloads the quarter covering its own `t`. A test with two rows, same `kic`, `t=200` then `t=900`, would settle it. Minimal fix: check that the cached file actually covers `t` (e.g. `np.any((time>QR[q][0])&(time<QR[q][1]))`), or key the filename by quarter.

**5. [low] `tools/analysis/weird_score.py` — diff line 431**
`oi = argv.index('--out'); argv[oi+1] = p1` raises `ValueError` if the user invoked with `--out=foo` (argparse accepts both forms). Minimal fix: also handle the `--out=...` spelling, or pass `--out p1` by rebuilding args from `a`.

**6. [low] `tools/analysis/weird_score.py` — diff lines 519–521**
`zz[sel] += side * 0.5 * rankdata(...)/(sel.sum()+1)` adds up to **0.5 in Z units** to values already clipped at `norm.ppf(1-eps) ≈ 3.4`. A star just past the reference max therefore ends up with `Z ≈ 3.65–3.9`, larger than the clip applied to in-sample stars, which is a discontinuity for both the IsolationForest and `extreme_pct`. This may be intentional (breaks the saturation past the max), but a test comparing a beyond-max star's Z against the clip bound would settle whether the magnitude was meant to be that large; if not, scale the nudge to the tail spacing (e.g. `eps`-fraction of the clip range) rather than a fixed 0.5.

---

## llm/facts/rev3/gaia_followups.diff

**7. [high] `tools/analysis/orbit_window_single.py` — diff lines 147–153**
`n0 = floor((t_lo - t0)/P) - 1; for n in range(n0, n0 + 6)` propagates only ~5 periods starting near `t_lo`, regardless of `P`. For any Gaia NSS orbit with `P < ~380 d` (most of them), the loop covers less than the 1520-day Kepler window and silently drops most conjunctions. Concrete: `P = 100 d`, `t_periastron` near 0 → the loop only checks `t ∈ [~0, ~400] d`; conjunctions at BKJD 600–1500 are never emitted, so real transits inside the window are missed. Minimal fix: `n1 = math.ceil((t_hi - t0)/P); for n in range(n0, n1 + 1):`.

**8. [low] `tools/analysis/label_overrides.py` — diff line 64**
`int(ov['kic'])` while the row uses `int(float(row['kic']))`. If an override CSV ever carries a float-formatted `kic` (e.g. `'10714072.0'`, common when exported from pandas), `int('10714072.0')` raises `ValueError`, is swallowed by the `except`, and the override silently never matches. Minimal fix: `int(float(ov['kic']))`.

---

## llm/facts/rev3/pixfit_yml.diff

**no bugs found** — the change is purely `run: echo ...` → block scalar with identical command text; YAML semantics and the `pixfit.conf` line-number extraction are unchanged.

---

## llm/facts/rev3/vet_v25_fixes.diff

**9. [medium] `tests/py/test_v25_v25.py` (new test `test_v25_occ_no_overflow_long_period`) — diff lines 22–24**
The test never reaches the code path it is named for. With `P=600`, `dur_h=0.5` → `dur=0.0208 d`, `ra=π·dur/P≈1.1e-4`, `tday≈55 K`, so `x/tday≈405 < 700`: the old `math.expm1(x/tday)` did **not** overflow (`expm1(405)≈1e175`, representable). To hit `OverflowError` the test needs `tday < ~32 K`, i.e. `dur_h < 0.16 h` at `P=600` (or a longer period). Moreover, with 4 quarters (~360 d) and `P=600`, the light curve likely contains zero transits, so `o['fails'] == 'no-data'` makes the assertion trivially pass. The test therefore passes on the unfixed code and cannot detect regression. Minimal fix: use e.g. `run(lc_with(8, 600.0, 0.05, 2000e-6, quarters=17), P=600.0, ep=55010.0, dur_h=0.05)` (confirming it raises `OverflowError` on the pre-fix code) and drop the `or fails == 'no-data'` escape.

**10. [low] `tests/py/test_v25_verdict_rules` — diff lines 13–14**
`o = dict(BASE, occ_max_frac=0.09, **sec); vp.verdict(o, 3, cuts={'kbonus': 1})` discards the return value and then reads `o['fails']/o['warn']`. This only works if `verdict()` mutates its input dict in place; if `verdict` returns a freshly-built dict (as the `o = verdict(...)` style in the preceding lines allows), this raises `KeyError`. Would settle by inspecting the tail of `verdict()` or simply assigning `o = vp.verdict(o, 3, ...)`.

---

## Verified correct (brief)

- `event_shifts` symmetric grid and significance criterion; `loo_median` leave-one-out neighbour selection; the TTV re-measurement gating (`len(dt) >= max(8, ceil(0.8·len(tr)))`, `edge <= 0.5`, `dm0 > depth > 0`) and the `ttv_coh_p` consecutive-transit Spearman with `alternative='greater'` are consistent.
- `occ_max_frac` overflow guard (`tday > 0 and x/tday < 700`) prevents `OverflowError`/`inf` for long periods; `occultation_ok` and its use in both the fail path and the `kb-secondary` check match the stated intent, and the phase/depth test inputs are self-consistent.
- `label_overrides.apply/_match`: matching order (koi, then period within 1e-4), no mutation of input rows, and the three unit tests exercise real match/no-match/no-mutation cases.
- `vet_periodic.event_shifts` and `loo_median` corner cases (constant series → p=1.0; non-finite shifts skipped; NaN transits skipped) appear handled.

## Uncertain / not flagged

- `test_weird_score_v2.py` `assert rank['1000001'] > 400`: it depends on the seeded random features of that one star, and the `--minbin 300` / 4000-star combination collapses the `n_good` bins to ~12, so the test doesn't strongly exercise the per-bin normalization. It can fail (not a "cannot fail" test), but a larger sample or smaller `--minbin` would make it test the intended property.
