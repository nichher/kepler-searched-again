## Findings

### 1. High — `odd_comet_summary.py` shared-time cut counts events, not stars; write-up says “many stars”

**File/lines:** `llm/facts/oddfull/odd_comet_summary.py:79-91`; write-up `llm/facts/oddfull/odd_transits_pilot.md:81-84`.

The cut is built from:

```python
lt = np.array([e[2] for e in allev if e[6] and e[3] >= 10])
...
cnt = np.bincount(...)
```

`allev` has one row per stored event; `odd_batch.py:74` stores up to `--top` events per star per flip, default 5. So a single variable star with five lopsided events in one half-day bin contributes 5 to `cnt`. The write-up says “a dip seen by many stars at the same time is the spacecraft” and “far more stars than usual”, but the code counts events, not distinct stars. A few active stars with several stored events can therefore make a bin “bad” without any shared spacecraft event.

The cut is applied identically to real and flipped after construction (`allev = [e for e in allev if ...]`), so the real/flipped symmetry is correct. The problem is the unit used to define bad bins.

**Smallest fix:** count unique KICs per bin, e.g. build `{(t//bin, kic)}` and bincount unique stars, then use the same `bad` set on all events.

---

### 2. High — `events.csv` contains only the top 5 events per star per flip, so summary counts are not “all dips”

**File/lines:** `llm/facts/oddfull/odd_batch.py:9,74`; `odd-hosted.yml.txt:39-41`; summary claims `summary.txt:15-16`; write-up `:86-99`.

`odd_batch.py` writes only `out['events'][:top]`, default `--top 5`, and the workflow does not override `--top`. With ~200,000 stars × 2 flips × 5 events, this explains the ~1,998,263 rows in `summary.txt`. Therefore `summary.txt`’s “real lopsided events with SES >= 10: 18966” and the star counts are counts among the stored top-5-per-star-per-flip events, not every qualifying dip. A star with five stronger non-lopsided events and a sixth lopsided dip at SES ≥ 10 will be missed entirely by the lopsided summary.

**Smallest fix:** either store all events above the SES floor (or at least the top N lopsided events separately) in `odd_batch.py`, or state explicitly in `summary.txt` and the write-up that all counts are among top-5 events per star per flip. For the comet search, silently truncating lopsided events behind stronger symmetric events is the wrong truncation.

---

### 3. Medium — `on_known()` applies the EB secondary-eclipse check to every non-KOI source, not just EBs

**File/lines:** `llm/facts/oddfull/odd_comet_summary.py:36-47`; write-up `:107-109` and shortlist doc `:8`.

The code says:

```python
if src != 'KOI':  # eclipsing binary: also the secondary eclipse near phase 0.5
```

That assumes every non-KOI row in `all_known_signals.csv` is an eclipsing binary. But the shortlist docstring explicitly refers to “known planet, TCE or eclipsing binary”. If the known file contains TCE/planet rows with `src` other than `'KOI'`, then a dip at phase 0.5 of a planet/TCE is labeled as `... (2nd)`, i.e. as sitting on a known signal, even though a planet has no secondary eclipse.

The phase formula itself is correct for an EB secondary: `((t-t0)/P) % 1 - 0.5` maps phase 0.5 to zero, and `ph2 * P` is in days. Primary phase `((t-t0)/P + 0.5) % 1 - 0.5` is also correct.

**Smallest fix:** apply the secondary check only when the source/label actually indicates an EB, e.g. `if 'EB' in src.upper() or 'eclips' in lab.lower():`. A one-line check of unique `source` values in `all_known_signals.csv` settles whether this is currently firing on planets/TCEs.

---

### 4. Medium — known-signal duration window is much too wide

**File/lines:** `llm/facts/oddfull/odd_comet_summary.py:40-46`.

The match is:

```python
if abs(ph * P) < max(d, 0.1) + 0.25:
```

where `d = duration_h / 24`. If `d` is the full transit duration, the half-width should be about `d/2`, not `d`. The extra `+0.25 d` is another 6 hours. For a 2-hour transit (`d ≈ 0.083 d`), the window is `0.1 + 0.25 = 0.35 d = 8.4 h` on each side of mid-transit. A dip 7 hours away from a known transit is labeled “on a known transit/eclipse”. For a short-period known signal, this can label a large fraction of random dips as known, reducing the “not on known” candidate count and making `on_known_signal` in `candidates.csv` unreliable.

**Smallest fix:** use half-duration plus a small margin, e.g. `abs(ph * P) < max(d / 2, 0.05) + 0.05`, and use the same half-width for the secondary check.

---

### 5. Medium — the write-up’s “90 dips on those 73 stars” is not supported; shortlist band counts double-count stars

**File/lines:** `llm/facts/oddfull/odd_comet_shortlist.py:52-57`; `classes.csv`; write-up `:95-99`.

`odd_comet_shortlist.py` prints per-SES-band **star** counts separately:

```python
r = len({e[0] for e in out[0] if lo <= e[3] < hi})
```

A star with one dip in SES 50–100 and another in SES 100–300 is counted in both bands. So the write-up’s “48 stars vs 25; … 25 vs 2” gives 48 + 25 = 73 only by adding overlapping band counts, not by counting unique stars. `classes.csv` has 90 dips but I count 69 unique KIC IDs, not 73. The “90 dips on those 73 stars” sentence therefore combines a bin-sum with a unique-star claim.

**Smallest fix:** print the unique-star total for `SES >= smin` separately, e.g. `len({e[0] for e in out[0]})`, and in the write-up say “69 stars” or whatever that unique count is. Do not add the per-band star counts unless they are explicitly disjoint.

---

### 6. Medium — shortlist “other flip < 8” cannot see 8–10 SES dips because it reads `events_ses10.csv.gz`

**File/lines:** `llm/facts/oddfull/odd_comet_shortlist.py:20-21,36-49`; write-up `:94-96`.

The shortlist’s default `--fmax` is 8, but it reads `events_ses10.csv.gz`. If that file really is SES ≥ 10 (as its name and the summary context imply), then a lopsided dip in the other flip with SES 8–9.99 is absent, `best[(kic, flip)]` stays 0, and the star is not rejected even though the stated cut says “other flip < 8”. The cut is symmetric between real and flipped, but weaker than advertised for both.

**Smallest fix:** compute `best` from the unfiltered `events.csv.gz`, or set `--fmax >= 10` and document it. If `events_ses10.csv.gz` actually contains all events, rename it; the current name contradicts the cut.

---

### 7. Medium — `odd_fap_table.py` sets the threshold per star-flip run, but describes it as per star

**File/lines:** `llm/facts/oddfull/odd_fap_table.py:15-28`; docstring `:4-5`.

`best` is keyed by `(kic, flip, method)`, so each real light curve and each flipped light curve is a separate run. `np.quantile(z, 0.99)` therefore sets the 99th percentile of **star-flip runs**, not of stars. If “a star counts as a false alarm when either its real or flipped curve crosses”, the per-star rate is about `1 - 0.99² ≈ 2%`, not 1%. The threshold is correctly computed separately per method (`th['lin']`, `th['tol1']`) and then applied to `r[m + '_z']` for the corresponding method; that part is right. It also correctly takes the max over both durations per `(kic, flip, method)` via `best`.

**Smallest fix:** either state “1% of star-flip runs” in the docstring/write-up, or collapse to per-star maxima `max(z_real, z_flip)` before taking the 99th percentile.

Also `best[k] = max(best[k], r['max_z'])` will raise `TypeError` if any `max_z` is `None` (`odd_fap.py:61` returns `None` when `tops()` is empty). Filter `None` or skip those rows.

---

### 8. Medium — `odd_fap.py` local z-normalisation is not automatically comparable to the planted-planet z scores unless the pilot used the exact same function

**File/lines:** `llm/facts/oddfull/odd_fap.py:24-35,56-61`; `odd_fap_table.py:29-38`; write-up `:45-46`.

`zspec_fast` normalises each period by the median/MAD of `MES` over ±0.1 dex in period. That is a sensible local periodogram normalisation, but the planted-planet scores in `inj2.jsonl` were produced by the pilot’s narrow-period-window scoring. The code comment says “as the pilot did”, but the review file set does not include `odd_pilot.py`, so this cannot be verified here. If the pilot used a different period window, a different median/MAD definition, or a different number of periods, then `th[m]` from `odd_fap_table.py` is not the same statistic as `r[m + '_z']`; the recovery table would be comparing two different z definitions.

A second subtlety: at the boundaries `pmin=1` and `pmax=300`, the ±0.1 dex window is truncated asymmetrically. That is probably minor because the grid is dense, but it means the first/last periods are normalised against a half-width window while interior periods use the full window.

**Test that settles it:** recompute a few planted-planet `lin_z`/`tol1_z` values directly with `zspec_fast` on the same period grid and compare with `inj2.jsonl`. If they match, the comparison is valid; if not, the thresholds cannot be applied to the old planted scores without re-scoring.

---

### 9. Low/Medium — `odd_comet_vet.measure()` says “3-cadence median” but uses a 3-cadence mean; `snr_point` is not the SNR of the reported depth

**File/lines:** `llm/facts/oddfull/odd_comet_vet.py:21,28-30,40-42`.

`np.convolve(..., np.ones(3)/3, mode='same')` is a mean, not a median. A single-cadence outlier can pull the reported depth and shift the inferred bottom. Also `depth` is the mean of three cadences, while `sig` is the point-to-point MAD of out-of-dip residuals; `snr_point = depth / sig` ignores the √3 noise reduction of the 3-cadence average and is not a point SNR. This does not invalidate the by-eye classes, but the `depth_ppm` and `snr_point` columns are less robust/less clearly defined than the docstring says.

**Smallest fix:** use `scipy.ndimage.median_filter` (or `np.nanmedian` over a 3-point window) if a median is intended, and either divide `snr_point` by `sqrt(3)` for the averaged depth or rename it.

---

### 10. Low — `odd_fap_table.py` labels all `mes_target < 14` as “MES 8–10”

**File/lines:** `llm/facts/oddfull/odd_fap_table.py:31`.

The second label is `('MES 8-10', lambda r: r['mes_target'] < 14)`. That is only correct if `inj2.jsonl` contains no plants with MES 10–14. Given the pilot table appears to have only 8–10 and 14–20 ranges, it probably is correct for this file, but the code does not enforce the lower/upper bounds. A plant at MES 12 would be silently reported as “MES 8–10”.

**Smallest fix:** use `8 <= r['mes_target'] <= 10` (or whatever the actual injection range is) and `14 <= r['mes_target'] <= 20`.

---

## Specific claims checked

### Shared-time cut applied the same way to real and flipped

**Verified correct in symmetry:** the bad-bin set is built from pooled real+flipped events, then the same `bad` set is applied to all rows in `allev` (`odd_comet_summary.py:81-91`), and `odd_comet_shortlist.py:31-42` reloads the same `bad_times.txt` and applies it to both flips. The only issue is that the bin count is events, not unique stars (finding 1).

### Known-signal phase/epoch units and EB secondary

**Primary/secondary phase formulas are correct** in units: `P` in days, `t0` and `t` in BKJD days, `ph * P` in days. The secondary formula maps phase 0.5 to zero. The duration window is too wide (finding 4), and the “secondary for every non-KOI” condition is wrong if non-KOI planet/TCE rows exist (finding 3).

### Real-vs-flipped counting

`odd_comet_summary.py:101-107` counts the best lopsided event per `(kic, flip)` after the bad-bin cut, so the summary table is per star per flip, not per dip. A star with both a real and a flipped dip is counted in both columns; the table does not give real-only vs flipped-only. That is acceptable if read as two separate columns, but the write-up should not imply disjoint counts. The shortlist enforces `other flip < fmax`, so its shortlist is closer to exclusive. The “73 stars” claim is wrong because it adds overlapping SES-band star counts (finding 5).

### Shortlist symmetric cuts

The lopsided cut, bad-bin cut, known-star exclusion, other-flip cut, and per-star `nmax` cut are all applied symmetrically to `flip=0` and `flip=1` in `odd_comet_shortlist.py:42-51`. The only real asymmetry is not real-vs-flipped, but the input file being `events_ses10.csv.gz` while `fmax=8` (finding 6).

### Vet depth/duration

The measurement is on the detrended residual `rr` from `op.prep(..., 3.0)`; depth is a 3-cadence mean, fall/rise are measured to the half-depth crossing on either side of the minimum. This is a reasonable by-eye diagnostic, but not a 3-cadence median as documented (finding 9). The window is asymmetric (`t0-0.75` to `t0+1.5`), appropriate for a tail, but the bottom is searched anywhere in that window, so an unrelated deeper point within 1.5 d can be reported as `t_min` rather than the requested `t0`.

### KIC 5125633 and KIC 9413755 “most likely bigger than Jupiter”

Under the assumption that the dip is a full transit of the catalogue star, the depth gives:

- KIC 5125633: `R_star ≈ 0.67 R_sun`, depth `≈ 0.08366` → `R_obj ≈ 0.67 * sqrt(0.08366) ≈ 0.194 R_sun ≈ 1.9 R_J`.
- KIC 9413755: `R_star ≈ 1.8 R_sun`, depth `≈ 0.009255` → `R_obj ≈ 1.8 * sqrt(0.009255) ≈ 0.173 R_sun ≈ 1.7 R_J`.

So the **radius estimate** “bigger than Jupiter” does follow from depth plus catalogue radius, if the dip is a transit/eclipse of the catalogue star and not a blend. But “most likely” does not follow from one dip and a radius alone: a blended background eclipsing binary, a grazing eclipse, a luminous companion, or an instrumental event can produce a single dip with a different inferred radius. Also a brown dwarf is typically about Jupiter-sized, not 1.7–1.9 R_J; the “brown dwarf” option in the write-up is physically less natural than “inflated giant planet or small star”. The safer statement is: “if this is a transit of the catalogue star, the occulting object would be about 1.9 / 1.7 R_J; a single dip cannot distinguish a small star, inflated giant planet, blend, or artifact.”

### Overstatements in the write-up

- “90 dips with SES ≥ 50 on those 73 stars” — not supported; unique KIC count in `classes.csv` is 69, and 73 comes from adding overlapping SES-band star counts (finding 5).
- “many stars at the same time” for the
