- **MED / sure** — `tools/analysis/exominer_xmatch.py:56`
  Code: `if d < 0.002 and (best is None or d < best[1]): best = (pn, d, m)`
  Failure: when the TCE table has both a half-period TCE and the true same-period TCE, both can give `d = 0`. If the half-period TCE appears first, `match_tce` keeps it because ties are not broken, then looks up the wrong ExoMiner score. This can change the KOI-FP cross-match verdict.
  Fix: prefer `m == 1` on ties, e.g. `if d < best[1] - 1e-12 or (abs(d - best[1]) < 1e-12 and m == 1): ...`.

- **MED / sure** — `tools/analysis/false_alarm.py:142-145`
  Code: `t, s = math.exp(-mu), 0.0; for i in range(k): ... return max(0.0, 1.0 - s)`
  Failure: for `mu > ~745`, `math.exp(-mu)` underflows to zero, so `s` stays zero and `poisson_sf(k, mu)` returns `1.0` even when `k >> mu` and the true tail probability is tiny. This can make real excesses look consistent with false alarms in `period_bins`.
  Fix: use `scipy.stats.poisson.sf(k - 1, mu)` or a log-space calculation instead of `1 - exp(-mu) * sum`.

- **MED / likely (check against one VizieR response)** — `tools/analysis/glow_followup.py:127-128`
  Code: `lines = [l for l in _get(q).splitlines() if l and not l.startswith('#')]` then `vals = [l.strip() for l in lines[3:] ...]`
  Failure: VizieR `asu-tsv` normally leaves two non-comment lines before data (column-name line and `---` separator). Starting at `lines[3:]` drops the first data row; for a single-entry rotation match, `vals` is empty and the catalogue match is reported as `None`.
  Fix: locate the `---` separator and start after it, or use `lines[2:]` if that output format is confirmed.

- **MED / sure** — `tools/analysis/event_systematics.py:90-104`
  Code: SQL query uses a bounding box, then `out.append((sep, k, r.get('kepmag')))` without testing `sep <= radius`.
  Failure: targets in the corners of the RA/Dec box up to ~`sqrt(2)*radius` away are included as “neighbours”; the neighbour common-mode statistics then use stars outside the requested radius.
  Fix: add `if sep <= radius: out.append((sep, k, r.get('kepmag')))`.

- **MED / sure** — `tools/analysis/fpp_triceratops.py:76,86,111`
  Code: `best = (0, ep)`; loop may return it unchanged; later `snr0[2]` is accessed.
  Failure: if no epoch-scan offset has at least 20 in-transit points, `refine_epoch` returns a 2-tuple and line 111 raises `IndexError` instead of reporting no usable transit.
  Fix: initialize `best = (0.0, ep, float('nan'))` or guard before indexing `snr0[2]`.

- **MED / check** — `tools/analysis/glow_followup.py:165`
  Code: `R[:, j] = gs.detrend(t, F[:, j], seg)[0] if np.any(F[:, j]) else 0.0`
  Failure: `fit4` uses `r, k = gs.detrend(...); t,r,q = t[k],r[k],q[k]`, so `k` is a validity mask. `pixel_map` discards `k`; if any cadence is excluded by `detrend`, those values remain in `R` and enter the regression, potentially biasing or NaN-corrupting `num`.
  Fix: use `r, k = gs.detrend(...)`, set `R[:, j] = 0`, and assign only `R[k, j] = r[k]` (or apply the same mask to `t`, `m`, and blocks).

- **LOW / sure** — `tools/analysis/glow_followup.py:285-291`
  Code: `dG = float(r['phot_g_mean_mag']) - float(g0['phot_g_mean_mag'])`; `share = 1 / (1 + 10 ** (0.4 * dG))`; `needed_intrinsic_amp=... amp_obs / share`
  Failure: for the target row itself `dG = 0`, so `share = 0.5` regardless of whether neighbours exist. The target’s `needed_intrinsic_amp` is reported as `2 * amp_obs`, which is wrong for an isolated target and also ignores multiple neighbours for real neighbours.
  Fix: treat the target row separately (`share = 1.0` or compute target/neighbour flux fractions over all Gaia sources) and only compute dilution from the summed neighbour flux.
