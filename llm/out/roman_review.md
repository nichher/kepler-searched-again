Found the following concrete bugs:

### `build_lc.py`

- **`build_lc.py:8,10` — pointing grouping splits valid pointings and mishandles RA=0/empty exposures.**  
  What goes wrong: `round(a*20)/20` snaps to fixed 0.05° bins, so two exposures of the same pointing on opposite sides of a bin boundary get different keys. Near RA=0, `359.99` and `0.01` also become unrelated keys; `nanmedian` of source RAs that straddle 0 can even return ~180°. An empty source catalog gives `nan`, and `round(nan)` raises `ValueError`. Concrete input: two exposures with median centers RA `10.0249` and `10.0251` (or `359.99` and `0.01`) are split, and only the slightly larger subgroup is retained at line 10. Fix: skip exposures with no finite coordinates and cluster circular sky positions using a tolerance around the first/median center rather than absolute rounding.

- **`build_lc.py:13-14,19-20` — missing finite-coordinate checks can crash `cKDTree`.**  
  What goes wrong: `good` does not require finite `ra_psf`/`dec_psf`, and `ok` checks `ra_psf` but not `dec_psf`. A source with `psf_flux>0`, `psf_flags==0`, finite RA, and `dec_psf=NaN` is passed to `cKDTree` query and raises `ValueError: x must consist of finite values`. Fix: require `np.isfinite(ra_psf) & np.isfinite(dec_psf)` in both `good` and `ok`.

- **`build_lc.py:16,20` — catalog cross-match is wrong across RA=0/360.**  
  What goes wrong: `rra*cosd` and `x['ra_psf']*cosd` are converted directly to Cartesian degrees without wrapping. A reference source at RA `0.001` and its counterpart at `359.999` are ~1.15 million arcsec apart instead of ~0.004 arcsec, so no match is made. Fix: subtract a reference RA and wrap differences to `[-180,180)` before multiplying by `cosd`, for both tree and query coordinates.

- **`build_lc.py:25-26` — empty bright-star selection silently makes the whole zero point NaN.**  
  What goes wrong: `med > percentile(...,70)` is strict. With one usable star, or all stars having equal medians, `br` is empty; `zp` becomes all NaN and all normalized fluxes become NaN. With no stars at `cov>0.8`, the percentile input is empty. Fix: explicitly handle an empty `cov>0.8` selection and choose the top-ranked bright stars (e.g. by sorting/rank) rather than a strict `>` threshold.

- **`build_lc.py:28` — precision is measured around literal 1 rather than each star’s baseline.**  
  What goes wrong: `Fn` is not guaranteed to have per-star median exactly 1 when a star has missing epochs or exposure throughputs vary. A perfectly constant star whose normalized flux is flat at `0.999` gets `rms ≈ 1.4826*0.001 = 1483 ppm` even with no noise. Fix: center each star first: `dev = Fn - np.nanmedian(Fn, axis=1)[:,None]`, then compute the scaled MAD from `dev`.

### `fetch_cats.py`

- **`fetch_cats.py:9-13,20-21` — failed downloads are silently dropped from the light curve.**  
  What goes wrong: after three failures `get()` returns `None`, and `ex.map` simply skips it. The final print only shows `len(ns),len(res)` but the saved data contain no record of which exposure vanished. Concrete input: one exposure returns HTTP 503 for all three tries; the resulting time series silently lacks that epoch. Fix: use backoff and raise or at least return/log failed names; do not save a partial set as if complete.

### `footprints.py`

- **`footprints.py:12-16` — fallback is triggered only when the polygon is missing, not when `start_time` is missing; fallback request is also unguarded.**  
  What goes wrong: if `s_region` occurs in bytes 60000–80000 but `start_time` occurs outside that chunk, `m` is found so the 0–120000 fallback is skipped and `t` stays `None`. Conversely, if the fallback is needed and that second request gets a transient error, it is outside any retry and aborts the whole script. Concrete input: polygon at byte 70000 and `start_time` at byte 50000; or a 503 on the fallback request. Fix: refetch when `not (m and st)`, and wrap the fallback in the same retry/error handling.

### `hdrs.py`

- **`hdrs.py:6-10` — fixed 60 kB read can silently miss header values; one failed request aborts all output.**  
  What goes wrong: keys such as `start_time` may lie beyond byte 60000—indeed `footprints.py` searches 60000–80000 for it—so `g()` returns `None` without attempting a larger/fallback range. In addition, any single HTTP error escapes `get()` and `ex.map`, preventing the JSON from being written at all. Concrete input: `start_time` at byte 70000, or one exposure returning HTTP 500. Fix: read a larger range or continue fetching until all requested YAML keys are found, and retry/catch per-exposure errors rather than aborting the entire batch.

### `lc_quality.py`

- **`lc_quality.py:5` — missing epochs are treated as zero deviations, i.e. flux exactly 1.**  
  What goes wrong: `X=np.where(np.isfinite(X),X,0)` turns a missing measurement into a perfect measurement on the baseline. This biases the SVD modes and dilutes every binned/running mean containing a gap. Concrete input: a star with one missing epoch in a 10-exposure window; its running mean is computed using 9 real values plus an artificial zero, reducing measured dip depth/noise. Fix: preserve a validity mask; use masked/SVD-compatible filling only temporarily, and use `nanmean`/valid counts for binned and running statistics.

- **`lc_quality.py:6-8` — strict bright-star threshold can select no PCA training stars.**  
  What goes wrong: `med[use] > percentile(med[use],80)` is false for every star when all medians are equal, or when the 80th percentile equals the maximum due to ties/small sample. Then `V` is empty and `R=X`: the code reports “PCA” results without applying PCA. Concrete input: one usable star, or several stars with identical `med`. Fix: select the top `k` rows by rank, with explicit fallback and a minimum sample check.

- **`lc_quality.py:11-13` — “1-hour” bins are actually fixed exposure-count bins and drop the tail.**  
  What goes wrong: `nb` is estimated from median cadence, but rows are grouped by consecutive index. Gaps in `t` therefore produce bins spanning much more than one hour, and `nbin=R.shape[1]//nb` silently discards up to `nb-1` trailing epochs. Concrete input: two observations separated by a one-day gap; exposures on both sides of the gap are averaged into the same nominal 1-hour bin, while the final partial hour is ignored. Fix: bin by actual time (`floor(t*24)`) and handle the final partial bin (or explicitly weight/count bins).

- **`lc_quality.py:19-20` — the box search includes any residual per-star baseline offset as a dip.**  
  What goes wrong: `R` is not recentered per star before the cumulative running mean. `r1` is centered by `robust`, but `run.min()` is not. A star with a constant residual offset of `-1e-4` and very small scatter produces a large negative running mean and can be ranked as a high-significance eclipse. Concrete input: a constant star whose normalized baseline is `0.9999` because of missing throughput epochs. Fix: subtract each star’s baseline (`nanmedian(R, axis=1)`) before forming the running sums, or run the search on median-subtracted light curves.

- **`lc_quality.py:11,19-20` — sparse/short time series crash when the estimated bin width exceeds the number of epochs.**  
  What goes wrong: with only three exposures at 66 s cadence, `nb≈54>T=3`; the running-window arrays are empty and `run.min(1)` raises `ValueError: zero-size array to reduction operation minimum`. Fix: set `k=min(max(1,nb), T)` and skip/guard binning and running searches when fewer than one valid window exists.

### `neighbours.py`

- **`neighbours.py:7` — program is guessed from a fixed substring of the filename.**  
  What goes wrong: `prog=n[2:6]` is not reliably the inventory program directory. For a valid inventory name such as `r00001_wfi01_f158_cal.asdf` under program `r00001`, this requests `roman/public/0001/L4/...` and gets 404/no data. Fix: pass the program explicitly (as `fetch_cats.py` does) or store it in each footprint record rather than slicing the basename.

- **`neighbours.py:16` — malformed/empty footprint polygon crashes before being skipped.**  
  What goes wrong: `np.array(fp['poly']).reshape(4,2)` raises `ValueError` whenever `poly=[]`, which `footprints.py` itself emits when it fails to find `s_region`. Concrete input: any footprint record with `"poly":[]`. Fix: check `len(fp['poly']) == 8` before reshaping and `continue` otherwise.

- **`neighbours.py:17-18` — footprint containment and catalog separation both fail across RA=0.**  
  What goes wrong: `Path(p).contains_point((ra,dec))` treats RA=359.9 and RA=0.1 as 359.8° apart, and `(df.ra_psf-ra)` is also not wrapped. Concrete input: star at RA `0.01`, footprint spanning `359.98–0.02`, catalog source at RA `359.995`; the star is rejected by the footprint and the source has separation ~1.3 million arcsec, so no neighbor is found. Fix: unwrap polygon longitudes relative to the star and compute `dra=((df.ra_psf-ra+180)%360-180)*cos(dec)*3600`.

### `overlap.py`

- **`overlap.py:8-9` — size check occurs after `reshape`, so it can never protect against bad polygons.**  
  What goes wrong: `p=np.array(fp['poly']).reshape(4,2)` executes first and raises on `poly=[]` or any length not 8; line 9 is unreachable protection. Concrete input: `"poly":[]` from a failed footprint parse. Fix: check `len(fp['poly']) != 8` before reshaping.

- **`overlap.py:10-14` — bounding box and `Path` test are not RA-wrap aware.**  
  What goes wrong: a footprint crossing RA=0 has raw vertices near both 0 and 360, so `lo/hi` spans nearly the entire RA range and `Path(p)` uses a huge 0–360 coordinate polygon instead of the small footprint. Stars inside the real footprint near RA=0 are missed or wrong stars are counted. Fix: unwrap all polygon and star longitudes around a circular center before computing the bounding box and point-in-polygon tests.

- **`overlap.py:18` — filter is extracted by fixed underscore position.**  
  What goes wrong: for a valid name such as `r00001_wfi01_f158_cal.asdf`, `split('_')[3]` is `cal.asdf`, not `f158`; the output `filters` column is wrong. Fix: extract the token immediately after `_wfi<det>_`, e.g. with a regex matching `_wfi[^_]+_([^_]+)_`.

### `s3ls.py`

- **`s3ls.py:8-9` — regex listing silently drops keys when optional XML fields differ.**  
  What goes wrong: the primary regex requires `<ChecksumAlgorithm>...</ChecksumAlgorithm>` (and a fixed field order) between `ETag` and `Size`. If a response contains a mix of objects with and without that element, the regex matches only the checksummed objects; because `keys` is nonempty, the fallback at line 9 is never used and the other keys are silently omitted. The fallback `.*?` also does not match newlines. Concrete input: a ListObjectsV2 response with one `<Contents>` containing `ChecksumAlgorithm` and one lacking it; the latter disappears, corrupting pagination/inventory. Fix: parse the XML with `ElementTree`, iterate every `<Contents>`, read `<Key>` and `<Size>` independently of optional fields, and unescape text properly.
