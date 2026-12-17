HIGH
- file: tools/k2/k2_pixcheck.py:143-146 (also 216, 249, 279)
  code: `boot = np.array([per_ev[RNG.integers(0, nev, nev)].mean(0) for _ in range(200)])`; `o["diff_snr"] = round(Dm[ap].sum() / (ap_sum.std() + 1e-12), 1)`; `pstd = boot.std(0) + 1e-12`
  failure: For a signal with `nev == 1` (or identical event images), every bootstrap image is identical, so `boot.std(0)`, `ap_sum.std()`, `ab.std(0)` and `ae` are all exactly 0. Dividing by `+1e-12` makes `diff_snr`, local SNRs, `target_share_snr`, `best_nb` SNR and `neg_pix_snr` enormous. A weak single-event dip can be reported as a confident `on_target`/`off_target`/`drift` instead of `weak`/`unclear`.
  fix: If `nev < 2`, set bootstrap-based SNRs to NaN (or use pixel/out-of-transit errors), and do not divide by `1e-12`; only compute bootstrap errors when `nev >= 2`.

- file: tools/harps/rvbank_blind.py:26-43, 50-53
  code: `if os.path.exists(p) and os.path.getsize(p) > 0: return p`; `with ... open(p, 'wb') as f: ... f.write(chunk)`; `if not os.path.exists(raw): with gzip.open(rv_path) ... open(raw, 'wb') ...`
  failure: `fetch()` writes directly to the final cache path. A timeout/interrupted download leaves a positive-size partial `/tmp/rvbank_*` file; the next run returns it as complete without retrying. Likewise an interrupted decompression leaves a partial `/tmp/rvbank.dat`, which is then read as the catalogue. This can silently truncate the RVBank table/positions and lose or corrupt all blind-search results.
  fix: Download/decompress into a temporary file and `os.replace()` only after complete success; delete temporary/partial files on failure and validate `Content-Length`/gzip EOF before caching.

MED
- file: tools/k2/k2_lcvet.py:73
  code: `prep = kd.prepare(p, trim_d, decor_w, knot_d, "auto")`
  failure: The search light curve may have been generated with `K2_FLUX=sap` or `K2_FLUX=pdc` (documented in `k2_dump.py`), but `k2_lcvet.py` always re-prepares with `"auto"`. If auto selects the other flux column, vetting metrics/flags are computed on a different light curve than the search detection.
  fix: Use `os.environ.get("K2_FLUX", "auto")` (or copy the choice used by the search) instead of hardcoding `"auto"`.

- file: tools/k2/k2_lcvet.py:198-214
  code: `cols = list(rows[0].keys()) + ["depth", "snr", ...]`; `r.update(vet(...))`; `fh.write("\t".join(str(r[c]) for c in cols) + "\n")`
  failure: Input detections commonly already have a `depth` column (search depth in ppm). `cols` then contains `"depth"` twice, and `r.update(out)` overwrites the original depth with the newly measured box depth. The output TSV has a duplicate `depth` header and loses the input depth.
  fix: Rename the vetting metric (e.g. `box_depth_ppm`) or skip/rename colliding columns before building `cols`.

- file: tools/k2/k2_deepcheck.py:110-112
  code: `LEFT OUTER JOIN has_ref AS h ON h.oidbibref = b.oid`
  failure: SIMBAD `has_ref` joins objects to bibliography via `h.oidref = b.oid` (as used in `k2_deepcheck2.py:78`); `oidbibref` is the bibliography id. This joins a bibliography id to an object id, so SIMBAD reference counts are wrong/empty for essentially all stars, corrupting the paper/vetting check.
  fix: Change to `ON h.oidref = b.oid`.

- file: tools/k2/k2_deepcheck2.py:81 (also tools/k2/k2_deepcheck3.py:45)
  code: `res[e]["simbad"] = " ".join(txt.strip().splitlines()[1:])[:120]` / `v = " ".join(txt.strip().splitlines()[1:])[:120]`
  failure: SIMBAD TAP returns TSV; joining lines preserves tabs inside each row. These strings are written into another TSV column without removing tabs, creating extra columns and misaligning the output rows whenever SIMBAD returns a match.
  fix: Replace tabs/newlines with spaces, e.g. `re.sub(r"\s+", " ", " ".join(...))`.

- file: tools/k2/k2_dump.py:110-115, 133, 253
  code: `m = np.convolve(r, np.ones(k) / k, mode="valid")`; called as `n6 = robust_cdpp(fg)` and `cd = robust_cdpp(flux[isgood]) * 1e6`
  failure: `robust_cdpp()` convolves a flat array. `fg`/`flux[isgood]` are concatenated over gaps, bad-quality cadences, and file boundaries, so the 13-cadence running means mix cadences separated by hours/days. The reported CDPP/noise (used to choose SAP vs PDCSAP and written as `rmscdpp1`) is not the 6.5 h noise of contiguous data and can be biased.
  fix: Split on time gaps/quality breaks and compute running means only within contiguous segments (or fill gaps before convolution and mask the edges).

- file: tools/harps/rvbank_blind.py:149-164, 260-265
  code: `YY = (w * y * y).sum() - Y * Y`; `p[...] = ... / (YY * D)`; `F = fap(p[i], n, M)`; `if F > 1e-3: break`
  failure: For a constant or near-constant RV series, `YY == 0` (or tiny); `gls()` returns NaN/Inf powers. `np.argmax` then returns index 0, `fap(nan, ...)` returns NaN, and `nan > 1e-3` is false, so the loop does not break: it records up to three spurious signals with `fap=nan` and writes them to `signals.csv`/`unexplained.csv`.
  fix: If `YY <= 0` or non-finite, return zero power; in the search loop also break/skip if `not np.isfinite(F)` or `not np.isfinite(p[i])`.

- file: tools/harps/harps_archive.py:264-268
  code: `mp = rp ** 3.58 if rp < 1.23 else ((rp / 0.80) ** 1.7 if rp < 11 else 318.0)`
  failure: The Neptune branch gives about 87 M⊕ at `rp = 11`, then the `else` branch jumps discontinuously to 318 M⊕ at `rp >= 11`. The expected RV semi-amplitude `kexp` is therefore wrong for giant planets near the cutoff (and the `min(mp, 318)` does not fix the jump).
  fix: Use a continuous Chen & Kipping relation (or interpolate/cap continuously) so mass is continuous at the 11 R⊕ boundary.

- file: tools/harps/harps_archive.py:285-287
  code: `cov = np.linalg.pinv((A * w[:, None]).T @ (A * w[:, None]))`; `sk = math.sqrt(max(cov[0, 0], cov[1, 1]))`
  failure: For amplitude `K = hypot(c0, c1)`, the uncertainty is not the square root of the larger diagonal covariance. When one phase coefficient dominates (or sin/cos are poorly constrained), taking `max(cov[0,0], cov[1,1])` overestimates or underestimates `sk`, so the reported `k_3sigma_ms` RV limit is wrong.
  fix: Propagate covariance with the amplitude Jacobian, e.g. `varK = (c0*c0*cov[0,0] + c1*c1*cov[1,1] + 2*c0*c1*cov[0,1]) / max(K*K, 1e-30)` and use `sqrt(varK)`.

- file: tools/harps/harps_archive.py:298-316
  code: `t = np.array(ts['rjd']); y = np.array(ts['rv']); e = np.array(ts['rv_err'])`; `ins = ts['ins_name']`; outer `except Exception as e: print('rv limit error', repr(e))`
  failure: `keep` is built only from columns present in the DACE response, and `ins_name` may be shorter/empty. If any DACE time series lacks `rjd`/`rv`/`rv_err` or has mismatched `ins_name` length, a KeyError/IndexError is raised inside the single outer `try`, aborting the RV-limit loop for all remaining stars and silently omitting their `limits.csv` rows.
  fix: Per time series, check `all(k in ts for k in ('rjd','rv','rv_err'))` and `len(ins) == len(t)`; otherwise `note(... 'too few columns')` and `continue`, keeping the outer try only as a last resort.

LOW
- file: tools/harps/rvbank_blind.py:233-235
  code: `# 5-sigma clip of nightly points`; `keep = np.abs(yb - med) < 8 * mad + 5 * eb`
  failure: The threshold is not a 5σ clip: it is `8*mad + 5*eb`, much looser than 5σ for normal nights, so genuine instrument glitches are kept; the code disagrees with its own comment.
  fix: Use a threshold consistent with the intended clip, e.g. `np.abs(yb - med) < 5 * mad` (or document/rename the actual criterion).
