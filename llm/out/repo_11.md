**HIGH — sure** — `tools/analysis/lit_check.py:99`  
`for m in re.finditer(r'(?<![\d.])' + re.escape(s) + r'\d*', text):`  
`period_in_text` allows arbitrary digits after a two-decimal rounded period, so a different period can be treated as our period. Example: our `P=24.2479` allows `s='24.25'`; a snippet saying `"24.255 d"` matches `24.25` + `\d*` and returns True, setting `lit_status=KNOWN` for a new candidate. Fix: parse the numeric token and compare numerically, or require exact token `(?<!\d)24\.25(?!\d)` and handle extra precision only for the truncated form with a rounding check.

**HIGH — check** — `tools/analysis/lit_check.py:232`  
`for src, lab, p in known.get(k, []):`  
`k` comes from `read_inputs`, which stores `r['kic']` as a string (`line 479`, and `kics` at line 485 are strings). If `xmatch_known.load()` keys are integer KIC IDs (likely for a CSV loader), every local `all_known_signals.csv` lookup silently misses, so known KOIs/TCEs/EBs are not found and candidates can be labelled `NEW`/`IN_PAPERS`. Fix: normalize keys in `src_local`: `known.get(int(k), known.get(k, []))`, or make `xmatch_known.load()` return string keys.

**HIGH — sure** — `tools/analysis/ground_check.py:80-83`  
`counts = a.asas_sn_id.value_counts()` … `a = a[a.asas_sn_id == counts.index[0]]`  
When the ASAS-SN cone contains more than one source, the code keeps the source with the most points, not the source nearest the target. Example: the target has 50 points and a neighbour 7″ away has 200 points; all ASAS-SN detrending, event finding, BLS/Lomb-Scargle/fold amplitudes are then computed on the neighbour, producing signals for the wrong star. Fix: pass target RA/Dec into `load_asassn`, compute separations from `ra_deg`/`dec_deg`, and choose the nearest source (or reject ambiguous cones).

**MED — likely** — `tools/analysis/gp_vet.py:494-495, 511-520, 340`  
`load_fit`: `masks = [gd.parse_mask(m) for m in (d.get("mask") or [])]`; `vet`: `masks = [gd.parse_mask(m) for m in (masks or [])]`  
The fit JSON mask strings are parsed in `load_fit`, then `main` passes those parsed dicts to `vet`, which calls `parse_mask` a second time. If `parse_mask` expects a comma-separated string (as implied by its CLI usage), any fit run with `--mask` crashes with `'dict' object has no attribute 'split'`; `--mask` override also double-parses. Fix: parse only once—either return raw strings from `load_fit`/`main` and parse in `vet`, or make `vet` accept already-parsed dicts.

**MED — sure** — `tools/analysis/gp_vet.py:364, 376`  
`sec_windows = extract_windows(lc, centres + phase * period, t14_h)` … `r = gls_depths(sec_windows, templates, theta)`  
For a phase whose shifted transit centres all fall outside the observed/masked data (plausible for long-period candidates with few transits), `sec_windows` is empty; `gls_depths` raises `ValueError("no windows to fit")` and aborts the whole vet instead of recording no coverage for that phase. Fix: `if not sec_windows: continue` (or append a no-coverage entry).

**MED — sure** — `tools/analysis/gp_vet.py:355-357, 410-415`  
`odd_even = {"even": _single(even, ...), "odd": _single(odd, ...)}`; `slope_split = {"rising": _single(rising, ...), "falling": _single(falling, ...)}`  
`_single` calls `gls_depths`, which raises if the window list is empty. A candidate with only one primary window has an empty odd/even side; a candidate whose GP slopes are all the same sign (or NaN/unclassified) has an empty rising/falling side; either crashes the vet. Fix: when a subset is empty, skip that test or report `depth=nan, err=nan` instead of calling `_single`.

**MED/LOW — sure** — `tools/analysis/ground_check.py:205-207`  
`err = np.sqrt((c[1] ** 2 * cov[1, 1] + c[2] ** 2 * cov[2, 2]) / max(amp ** 2, 1e-30))`  
The uncertainty on `amp = hypot(c1, c2)` omits the covariance term: the variance is `(c1² cov11 + c2² cov22 + 2 c1 c2 cov12) / amp²`. With uneven phase sampling, `sin` and `cos` are correlated and the reported amplitude error is wrong. Fix: include the cross term before taking the square root.
