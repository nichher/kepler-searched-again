**HIGH**
1. **scorecard_summary.py:44-46** — `cnt = Counter(r.get('outcome','fail') for r in rows if r['version']==v and r['kind']==kind)` / `exp = len(stars)*a.per_star` / `cnt['missing'] = exp - sum(...)`  
   Failure: outcomes are counted over all CSV rows for the version/kind, including rows for stars outside the quiet list, extra injection indices, or duplicate rows, while the denominator `exp` counts only the expected `(quiet star, j, kind, version)` set. Completeness/blends can be wrong and can exceed 100%.  
   Fix: filter rows to expected keys before counting, or count outcome per expected key.

2. **scorecard_summary.py:54-58** — `sel = [r for r in rows ...]` / `line.append(... k/len(sel))`  
   Failure: SNR-binned completeness uses only rows that arrived. Missing injections are silently dropped from the denominator, so hard/no-result injections are excluded and completeness is inflated by selection.  
   Fix: join missing expected injections to their injected SNR from the injection manifest and include them as failures/missing in each bin (or label the bin as “rows received only”).

**MED**
3. **pilot_report.py:63-65** — `done = [l for l in misses if 'missing' not in l and 'fail' not in l]` / `n_ok = ... status == 'ok'` / `n_ok - len(done)`  
   Failure: `fallback` does not contain `missing` or `fail`, so fallback-star misses are included in `done` but subtracted from `n_ok`, which counts TCEs only on `ok` stars. The “among stars searched so far” recovery fraction is understated and can even go negative.  
   Fix: restrict `done` to misses on `status == 'ok'` stars, or also exclude `'fallback'`.

4. **scorecard_summary.py:64-69** — `p = sum(... for r in m)` / `exp = a.fa_expected or len(m)` / `print(... p / exp ...)`  
   Failure: pass count `p` is over all rows read, not over the expected set. If `--fa-expected` is smaller than `len(m)`, or duplicates/extra rows exist, `p` can exceed `exp`; the printed rate is wrong and Wilson can receive `k > n`, producing a negative variance/domain error.  
   Fix: restrict `m` to expected rows and validate `0 <= p <= exp`; treat absent expected rows as not-pass.

5. **shared_glitches.py:205** — `f"{... {' '.join(map(str, sorted(v['kics'])[:200]))}\n"`  
   Failure: any flagged interval with more than 200 stars silently loses the remaining KICs in `*_flagged.csv`, contrary to the file’s purpose of listing the stars for confirmation.  
   Fix: write all `sorted(v['kics'])`, or put the full list in a separate file.

**LOW**
6. **pilot_report.py:133-135** — `for key in ('octave', 'search'):` / `if m: T['rss_octave'].append(...); T['rss_search'].append(...)`  
   Failure: the same regex result is appended once per loop iteration, i.e. twice per star. `statistics.median` and the p90 calculation on the duplicated vectors are skewed.  
   Fix: remove the outer loop and parse/append once.

7. **shared_glitches.py:118-120** — `return v[len(v) // 2] if v else 0`  
   Failure: for even-length lists this returns the upper middle element, not the median, biasing `local_rate` upward and changing which windows are flagged.  
   Fix: use `statistics.median(v)` or average the two middle elements.

8. **pilot_recovery.py:113** — `elif len(ds) == a.passes: c = 'pass limit reached without match'`  
   Failure: `ds` contains detections, not passes run. If the search reaches the pass limit and the final pass is below threshold, the final pass is not appended to `ds`, so `len(ds) == a.passes - 1` and the TCE is misclassified as `no matching detection` instead of `pass limit reached without match`.  
   Fix: base this on the number of passes present (`len(rows) == a.passes`), or return the pass count from `detections()`.
