- **MED / sure** — `tools/analysis/odd_fap_table.py:52-52`, `tools/analysis/odd_inj2_table.py:6-7`
  Code: `R = [r for r in map(json.loads, open(inj)) if r['kic'] != 8739797 and r['mes_target'] > 0]` and `nul = [r for r in R if r['mes_target'] == 0]`
  Failure: `odd_pilot.run_inj2()` writes error records like `{'kic':..., 'mode':'inj2', 'error':...}` with no `mes_target` (odd_pilot.py:187). One failed star in `inj2.jsonl` makes both tables raise `KeyError: 'mes_target'` and prevents the whole recovery table.
  Fix: filter error records before `mes_target`, e.g. `if r.get('mode')=='inj2' and 'mes_target' in r`, or `not r.get('error')`.

- **MED / likely** — `tools/analysis/odd_fap.py:86-91` with `tools/analysis/odd_fap_table.py:35,57`
  Code: `for rows in ex.map(one, jobs): ... fo.write(...)`; table uses `allstars` and scores every star for both flips.
  Failure: if one flip/duration job for a star raises, earlier jobs for that same KIC may already have been written to `fap.jsonl`, but the remaining flip is absent. `allstars` includes the star, `score(k, missing_flip, ...)` returns 0, so the 99%/95% blank threshold is computed with artificial zeros and is biased low.
  Fix: buffer all rows for a KIC and write only after both flips and all durations succeed, or in the table require both flips/methods present before including a star.

- **MED / likely** — `tools/analysis/microlens_search.py:440-443`
  Code: `near = [e for e in r['top'] if abs(e['t0'] - par['t0']) <= win]`; `hit_any=bool(near)`
  Failure: `r['top']` is truncated to `--top` events (default 5). An injected event can be present with `znorm >= min_z` in the full event list but rank 6+, so `near` is empty and `hit_any=False`; injection recovery statistics are undercounted.
  Fix: compute `near` from the untruncated event list returned by `_search` (or return/store all event times), not from `r['top']`.

- **LOW / likely** — `tools/analysis/odd_pilot.py:364-367`
  Code: `kk = np.concatenate([np.zeros(k.size), k])`; `sm[tau], _ = ot.ses(r, kk[::-1])`
  Failure: with even length `2m`, `kk` puts the comet peak at cadence `i`; reversing `kk` puts the mirror peak at `i-1`, but `mirror_ses` is evaluated at the same event index `i`. This underestimates the mirror SES by one cadence, biasing `asym = ses - mirror_ses` upward and potentially classifying borderline symmetric events as lopsided.
  Fix: construct the mirror around the same center, or evaluate `sm[tau]` at the matching center (`i-1`/`i+1` as appropriate).

- **LOW / check** — `tools/analysis/microlens_summary.py:63,132`
  Code: header `t_start_mjd`, and `L.append(f"- KIC ... t0 {c['t0']} MJD ...")`
  Failure: Kepler FITS `TIME` (and the other odd/comet tools in this repo, which write `t_bkjd`) is BKJD, not MJD. If `weird_fetch.py` preserves Kepler `TIME`, these outputs are mislabeled by ~4832.5 days for cross-matching.
  Fix: label as BKJD, or convert explicitly (`MJD = BKJD + 4832.5`) before writing.
