# Code review

## Findings

### 1. `fc4b8cb7` — `tools/gaia/gaia_fetch.py` line 11: case-sensitive fallback loses the DR4 `source_id` column
Severity: **medium**.

```python
if c4 is None and c3 and c3 != 'source_id' and 'source_id' in nb:
    c4 = 'source_id'
```

`c3`'s discovery one line above is case-insensitive (`'source_id' in c.lower()`), and `eb48539d` documents that the archive does return `SOURCE_ID` in upper case. The fallback literal check `'source_id' in nb` is case-sensitive, so when the DR4 neighbourhood *table description* comes back upper-case (e.g. `nb = ['DR3_SOURCE_ID', 'SOURCE_ID']`), `c3` is `'DR3_SOURCE_ID'`, `c3 != 'source_id'` is true, but `'source_id' in nb` is false and `c4` stays `None`. The `if c3 and c4:` block at line 15 then skips the entire DR4 fetch silently.

Minimal fix:
```python
c4 = next((c for c in nb if c.lower() == 'source_id'), None) if c4 is None and c3 and c3 != 'source_id' else c4
```
(would also drop the later `c4.lower()` and use `nbt[c4]` directly, or keep both).

A test with a schema/query response that has `SOURCE_ID` in upper case (the case `eb48539d` says the archive actually returns) would settle whether this is a live bug or only shows up on some Gaia schema responses.

### 2. `74b20203` / `e3cb301c` — `tools/analysis/comet_centroid.py` around lines 316–329: `meas` not checked for None
Severity: **low**.

`centroid_measurement()` returns `None` when the window supplies too few finite cadences (line 148 `if len(679) < 60: return None`). For the *null* controls the fix in `e3cb301c` filters those out correctly (`if n is not None: nulls.append(n)`), and enforces at least 10 valid controls. But the real-dip measurement `meas` is not checked:

```python
meas = centroid_measurement(t, series[c1], series[c2], t_dip, rel, f_clip, quality)
...
"shift_px": meas["shift_px"],
```

If the real dip window has a large gap or falls across a season edge (fewer than 60 good cadences), `meas['shift_px']` raises `TypeError: 'NoneType' object is not subscriptable`.

Minimal fix: before the null loop, `if meas is None: result[label] = None; continue`.

### 3. `74b20203` — `tools/analysis/comet_centroid.py` `difference_image` (fixed by `e3cb301c`)
Severity: **low / already fixed**.

The initial version had `fmax = f.max(); in_dip = f >= IN_FRAC * fmax` (lines 238–239). If LC and TPF cadence times don't line up on `round(x, 6)` (or all `f` are zero), `fmax = 0`, `in_dip` becomes *all* cadences true, and the "difference image" is silently `out − mean(all)`. `e3cb301c` replaced this with a raise on `fmax <= 0` and a stricter `in_dip`. The older noise formula `std/ sqrt(n_in)` similarly underestimated by √(1 + (π/2)·n_in/n_out). Both are fixed in the same batch — flagging for the record only.

## Verified correct (briefly)

- **`0a01c46d`** `fitq` CROWDSAP fix: `vd_sel = cq²·vd_raw`, `dref·cq/sqrt(vd_sel) = dref/sqrt(vd_raw)` is invariant to `cq`; the old `dref/sqrt(vd_sel) = dref/(cq·sqrt(vd_raw))` inflated crowded quarters by 1/cq exactly as the comment claims. The legacy-row shim (`cen_sig_det`/`cen_offset_pix_det` from `cen_sig`/`cen_offset_pix`, guarded by `'cen_mirrored' not in o`) and the mirrored+uncalibrated `centroid-sky-offset` warning both reproduce the tests I traced by hand.
- **`30dc6244`** the kbonus tests (`fails({})==[]`, `fails({'snr_clip':9})==['kb-snr-clipped']`, `fails({'sec_sig':6.0})==['secondary']`, `fails({'sec_sig':4.5·√2,'null_chi2red':2.0})==['kb-secondary']`) are consistent with the new `KBONUS_CUTS` thresholds and the “don't double-report `secondary`” guard; adding `kb_*` keys to a cuts dict without `kbonus` genuinely doesn't change the verdict.
- **`23e3f948`** sharding + env plumbing (`VET_TRANSFORM=invert F=$f V=$v` exported to xargs→bash→subshell), hard-coded 2235 denominator, wilson formula, and the v23→v24 delta diagnostics all look right.
- **`b1d20bd7`** `_cd_ok`, `pooled_in` vs `fin` distinction, `cq <= 1` clamp, `use_sky` orient-unknown guard, and `not isfinite(co5)` fallback are all consistent with the surrounding logic as far as could be confirmed from the diff alone.
- **`e3cb301c`** noise formula: `σ · sqrt(1/n_in + (π/2)/n_out)` matches the variance of `median(n_out) − mean(n_in)` for Gaussian samples; the `fmax <= 0` raise closes the "all cadences in-dip" path.
- **`e8cdcfc3`** `load`, digitising edges (the upper `t1 + width` guarantees `idx ≤ len(edges)−2`), `pairs` dedupe via `np.unique(..., axis=0)`, Bonferroni denominator `nwin_total`, merging with `pad`/`merge`, and gap detection at 0.1 day granularity all look right; the synthetic test's 40 planted events at 800.2 (σ=25, so th = 8 and 15 only) should clear the Bonferroni cut by many orders of magnitude while the 20 000-star random pool should not.
- **`89747276`** `BKJD_TO_MJD = 54832.5` (correct: `MJD = BJD − 2400000.5`), `T0/T1` in MJD, `times()`, ratio drift criterion, phase-minimum `hit` check, and `ephem_chance` phase-shift control all look right.
- **`74b20203`/`e3cb301c`** `find_quarter_files` regex and TPF naming (`kplr…-{stamp}_lpd-targ.fits.gz`), pixel-to-WCS convention (`pk[0]` row, `pk[1]` col, `world_to_pixel_values` returns x,y), and the `-g` design column with `coef[3] = d` are correct.
- **`da9a48c9`** dedupe, exclude filtering, seeded shuffle, header comment (skipped by later reads) and prefix-stability guarantee work as advertised.
- **`e35fcdfc`**, **`eb48539d`**, **`4bda30be`**, **`daab265a`**, **`f6c583f3`** shell/CI plumbing (env exports, `EXTRA_Q` fallthrough into `vast_bench.sh`, `OUT=$OUT/$s` passthrough, seed bump) look correct.
