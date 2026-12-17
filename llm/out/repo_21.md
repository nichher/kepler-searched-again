Looking at these files, I found the following real bugs (sorted by severity):

---

**1. MED / sure — `tools/make_ses.py:51-60` — same-cadence partial overlap over-counted**

```python
same = kl == kr
...
corr += np.where(vl, fl_ * a[klc], 0) + np.where(vr, fr_ * a[krc], 0)
norm2 += np.where(vl, fl_ ** 2 * b[klc], 0) + np.where(vr, fr_ ** 2 * b[krc], 0)
```
`fl_ = (kl + 0.5) - lo`. When the transit box fits entirely inside a single cadence (`kl == kr`, i.e. box width `D = dur_h·60/CAD_MIN < 1`, so `dur_h < ~0.49 h`, relevant for USP passes), `fl_` is the distance from `lo` to the *end* of cadence `kl`, not to `hi`. `vr` is disabled by `~same`. So the overlap is over-counted by `(kl+0.5) - hi`, inflating both `corr` and `norm2` (and `cover`) for those sub-samples; the resulting SES can be biased for short durations.
**Fix:** in the `same` case use the box width: `fl_ = np.where(same, hi - lo, (kl + 0.5) - lo)`.

---

**2. MED / check — `tools/kr_search.cu:530` — origin parity may disagree with the pulse width actually used**

```c
for (long k = 0; k < ndur; k++) orig[k] = ((long)lround(durs[k] * cph) % 2) ? t0 : t0s;
```
`orig[k]` is set from the parity of `lround(dur_h·cph)`. But the pulse width actually used for whitening/folding is `wh_pulse_width(cph, dur)`. If `wh_pulse_width` rounds differently (floor / ceil / round-half-to-even) the two can disagree at a half-cadence boundary, giving `orig[k]` the wrong `t0` vs `t0s` and shifting every reported epoch by half a cadence (0.25 min–0.5 min) for those durations.
**Fix:** use the same width the whitener uses: `((wh_pulse_width(cph, durs[k]) % 2) ? t0 : t0s)`. (needs `src/whiten.*` to confirm.)

---

**3. MED / check — `tools/kr_search.cu:340` — injection list not filtered by KIC**

```c
if (sscanf(line, "inj %ld %lf %lf %lf %lf", &k, &P, &t0, &dep, &dur) != 5) continue;
if (!(P > 0 && dur > 0 && isfinite(t0))) continue;
```
The KIC read into `k` is discarded; every `inj …` line in `KR_INJ_FILE` is applied to *every* star it is run for. If the `.inject` table contains rows for multiple KICs (a shared table), each star receives every other star's injections, and the `.sig<j>.f64` file index (line 345) is the global line index rather than a per-star index, so the wrong signal file is also loaded.
**Fix:** if the table can hold multiple stars, skip non-matching KIC rows and renumber the `.sig` index per-star; if the table is guaranteed per-star, drop the misleading `k` field or document it.

---

**4. LOW / sure — `tools/kr_search.cu:674` — `minm` initialised to 0 rather than +∞**

```c
int32_t bi = 0, nab = 0; float minm = 0;
...
if (mn[i] < minm) minm = mn[i];
```
If every period's `mn[i]` is positive, `minm` stays 0 instead of the true minimum, so the `fold …` line reports a minimum MES of 0 that never occurred. (Common case: `mn` is the min-MES per period and there are always some negative values, so this only bites on all-positive inputs.)
**Fix:** `float minm = INFINITY;` (printed value will then be the true minimum).

---

No HIGH findings in this batch. The remaining files (`make_synth.c`, `rv_archive_check.py`, `rv_archive_check2.py`, `rv_stellar4.py`, `rv_vizier3.py`) had no real bugs worth reporting: they wrap each source in `try/except` and log failures, which is intentional, and the reporting of "found" counts (dropping errors from the sum in `rv_archive_check.py:157`) is design, not a wrong result.
