- **HIGH** — confidence: likely — `tools/analysis/tess_deep.py` lines 264–269:
  `a = np.searchsorted(...); b = np.searchsorted(...)`  
  `same = (b > a) & (ser.sec[np.clip(a, 0, n - 1)] == ser.sec[np.clip(b - 1, 0, n - 1)])`
  
  Failure: a predicted transit just inside a sector edge has its search window clipped to the first/last data point of that sector. Both clipped endpoints still have the same sector id, so `same=True` even though half the window is missing. `local_depth` then uses a one-sided baseline, and `stack` accepts it whenever `k >= need*nexp` and `no >= 10`. Near-edge transits get biased depths/errors, which can change `backs`/`rules out`.  
  Fix: require the full window to be present, or require both baselines: return/check `n_l > 0 and n_r > 0` (and that `ser.t[a]`/`ser.t[b-1]` lie inside the requested window) before accepting a measurement.

- **MED** — confidence: sure — `tools/analysis/tess_deep.py` lines 870–874:
  `s_, n_, _ = kser.box(...)`  
  `j = int(np.argmax(np.where(n_ > 0, s_ / np.sqrt(np.maximum(n_, 1)), -np.inf)))`  
  `t1 = t00 + dts[j]; depth = float(s_[j] / n_[j]) if n_[j] else dep_in`  
  `res['kepler'] = dict(t1=t1, depth=depth, snr=float(depth / (ksig / math.sqrt(max(n_[j], 1)))))`
  
  Failure: if a single candidate falls in a Kepler data gap, all `n_ == 0`. `argmax` returns `j=0`, so `t1 = t00 - dur`, `depth = dep_in`, and `snr` is computed as if `n=1`. This fabricates a credible Kepler detection at the wrong time and then runs the TESS single-transit scan/exclusion from that wrong epoch.  
  Fix: if `(n_ > 0).sum() == 0` (or `n_[j] == 0`), stop and report no Kepler coverage / error; do not use `max(n_[j],1)` to manufacture an SNR.

- **MED** — confidence: check — `tools/analysis/vet_inject.py` lines 41–42:
  `if l.startswith('tce ') and len(p) > 11 and p[11] == '1':`  
  `tces.append(dict(P=float(p[5]), ep=float(p[6]), mes=float(p[4]), dur=float(p[3]), pas=int(p[2])))`
  
  Failure: the TCE is filtered using column `p[11] == '1'`, but the pass flag written to output is `int(p[2])`. Unless the star-file format happens to duplicate pass in both columns, either the filter uses the wrong pass column (dropping/keeping wrong detections) or `det_pass` reports a different column. This biases `vet_inject` completeness and `det_pass`.  
  Fix: use one pass column consistently, e.g. `pas=int(p[11])` and filter `p[11] == '1'`, or filter `p[2] == '1'` if `p[2]` is the pass field.

- **MED** — confidence: sure — `tools/analysis/tess_pair_eval.py` lines 73–75:
  `r.update(snr_exp=j.get('snr_exp'), log10_bf=j.get('log10_bf'), ...`  
  `tess_depth=j.get('tess_depth_ppm'), tess_depth_err=j.get('tess_depth_err_ppm'), ...)`
  
  Failure: `tess_deep.py` writes the natural-log Bayes factor as `lbf`, and stores TESS depth as `depth_prior_mean`/`depth_prior_err`; it does not write `log10_bf`, `tess_depth_ppm`, or `tess_depth_err_ppm` into the JSON. The pairing report therefore shows blank/`None` `log10 BF` for controls and missing TESS depth/error fields, corrupting the pilot evaluation output.  
  Fix: use `log10_bf = j.get('lbf')/math.log(10)`, `tess_depth = j.get('depth_prior_mean')*1e6`, `tess_depth_err = j.get('depth_prior_err')*1e6` (or read `summary_*.csv`).

- **MED/LOW** — confidence: likely — `tools/analysis/tess_deep.py` lines 696:
  `fl = np.nansum(F[:, ap], axis=1) - ap.sum() * bkg`
  
  Failure: if any aperture pixel is NaN for a cadence, `nansum` ignores that pixel but `ap.sum()*bkg` still subtracts background for every aperture pixel. The extracted flux is systematically low for that cadence; quality/NaN cadences can bias aperture photometry and the product/noise selection.  
  Fix: subtract background only for finite pixels, e.g. `np.nansum(F[:, ap], axis=1) - np.sum(np.isfinite(F[:, ap]), axis=1) * bkg`.

- **LOW** — confidence: sure — `tools/analysis/vet_inject.py` line 63:
  `w = csv.DictWriter(fh, fieldnames=list(rows[0]))`
  
  Failure: when no injected signal is recovered (`rows` empty), this raises `IndexError` instead of writing an empty CSV and printing the zero-recovery summary.  
  Fix: define the output fieldnames as a constant or guard `if rows: fieldnames=list(rows[0]) else: fieldnames=[...]` before creating the writer.
