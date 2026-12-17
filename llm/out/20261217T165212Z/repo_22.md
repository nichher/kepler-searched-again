# Bug findings

---

## 1. tce key/value parsing likely skips the first pair — `det` becomes 0

**Severity:** HIGH — **Confidence:** check (depends on the tce line format emitted by `kr_search.cu`, not in this batch)
**File:** `llm/facts/repo/tools/sc/sc_report.py:53`
```python
kv = dict(zip(w[10::2], w[11::2]))
...
epoch_bkjd=float(w[6]) - BKJD2MJD, ntr=int(w[7]), det=int(kv.get('det', 0))))
```

The fixed fields of a tce line are `w[0..7]` (`tce`, kic, npass, dur_h, mes, period, epoch, ntr). The `star` line in the same parser (line 50-51) starts its key/value pairs immediately after its fixed fields (`w[3::2], w[4::2]`). For the tce line the code starts the pairs at `w[10]`, silently discarding `w[8]` and `w[9]`. If the first key/value pair after `ntr` is `det 1` (the natural continuation of the `star`-line convention), then `kv` never contains `det` and `det == 0` for every TCE.

**Failure:** every detected TCE is silently dropped by `if t['det']:` at line 222 → `sc_report.py` reports zero detections forever, `sc_vet_batch.py` never vets anything. If instead there are two fixed numeric columns at `w[8..9]`, this is benign — hence "check".

**Fix:** align with the `star` convention: `kv = dict(zip(w[8::2], w[9::2]))` (after confirming the emitting line format), or better, expose `det` as an explicit fixed field `w[8]` and parse the coincident pairs from `w[9::2], w[10::2]`.

---

## 2. `whiten_golden.c` does not validate `ofill` or `posg` before use

**Severity:** MED — **Confidence:** check (depends on `wh_star_init` handling of `nfill < 0` / `NULL`)
**File:** `llm/facts/repo/tools/whiten_golden.c:86`, `:124`
```c
if (!qlab || !oind || !flux0 || !flux1 || !wfl ||
    nl != n || no != n || n1 != n || nw != n) {
  ... return 2;
}
...
if (!ctx || wh_star_init(&st, ctx, flux1, lab, (int)n, out, ofill, (int)nf) || ...
```

A missing `in_outfill.f64` or `pos_outliers.f64` leaves `ofill == NULL, nf == -1` (from `read_f64`), but the guard does not include `!ofill || nf < 0` or `!posg || np < 0`. The init call receives `ofill=NULL, nf=-1`; if `wh_star_init` dereferences or does not reject `nfill < 0`, this is a crash / UB rather than the intended clean "missing or inconsistent input files" message. (`posg` is benign downstream because `npos == np` fails, but `ofill` reaches the initializer.)

**Failure:** corrupt partial golden directory → crash instead of the intended exit 2.
**Fix:** add `|| !ofill || nf < 0 || !posg` to the line-86 guard (and validate `nf == n` if the file is expected non-empty).

---

## 3. `whiten_units.c` reflect/owt comparisons silently discard NaNs via `fmax`

**Severity:** LOW — **Confidence:** sure
**File:** `llm/facts/repo/tools/whiten_units.c:72`, `:92`
```c
for (long i = 0; i < n1; i++) { e = fmax(e, fabs(x[i] - y[i])); my = fmax(my, fabs(y[i])); }
```

C99 `fmax` returns the non-NaN argument, so an element where `x[i]` or `y[i]` is NaN is silently ignored; `e` never reflects it and the test passes. Compare with `movmad` above (line 55-58), which uses `!(r <= e)` and does catch NaN. A buggy C whitening kernel returning NaN in a reflection fill or OWT would pass the `reflect`/`owt` unit checks against the golden data.

**Failure:** `wh_reflect_fill` (or `wh_owt`) returns NaN at one index → the max-abs-diff is not flagged and the test reports "ALL OK".
**Fix:** use `!(d <= e) ? d : e` (or check `isnan(x[i]) || isnan(y[i])`) instead of `fmax`, matching the `movmad` pattern.

---

(Note: `whiten_golden.c:157` similarly lets a NaN whitening-coefficient error skip the "worst location" diagnostic (`werr > 1e-12` is false for NaN) even though `check()` correctly fails; cosmetic only, not counted.)
