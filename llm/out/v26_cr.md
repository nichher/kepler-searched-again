## (a) Status of the three intended fixes

1. **Secondary `gated` — partially fixed.** Fresh, fully-populated rows implement the stated rule: `vet_periodic_v26.py:1074-1083`, default at `:1023-1024`. Missing confirmation columns yield scaled significance because NaN comparisons are false. It is not robust when v2.6 itself produces NaN confirmation statistics; see H1.
2. **Odd/even Welch — partially fixed.** Fresh rows compute per-class \(n-1\) dof, Welch dof and \(p\) at `:677-696`, helpers at `:976-989`, and verdict uses \(p<0.0026998\) at `:1054-1061`. NaN empirical values fall back correctly. Re-scored v2.5 rows without \(p\), however, retain the miscalibrated \(t\ge3\) rule; see M1.
3. **`--kbonus` secondary — fixed.** `kb-secondary` now uses the mode-selected `ss` at `:1129-1131`, including gated confirmation. The remaining `tier` caveat is only that `ss` does not represent tier’s separate \(\ge3\sigma,\ge10\%\) branch, but that branch already produces `secondary`, which suppresses `kb-secondary`.

## (b) Severity-ranked new findings

### High

**H1. Gate silently passes a strong EB when confirmation statistics are NaN/missing.**  
Lines `:1078-1083` treat NaN scan/half results as “unconfirmed” and substitute scaled significance; `secondary-local` is likewise disabled by NaN comparisons at `:1100-1103`. `vet()` can generate those NaNs with too few scan windows, zero MAD, or insufficient cadences in one mission half at `:722-738`.  
Failing row, using the tests’ `BASE`:
```python
dict(BASE, depth_ppm=1000, sec_depth_ppm=400, sec_sig=20,
     null_chi2red=100, sec_sig_scan=np.nan, sec_scan_cut=4.49,
     sec_half_min=np.nan, sec_phase=0.37)
```
Result: `ss=20/10=2`, no `secondary`/`secondary-local`, pass, despite a raw \(20\sigma\), 40%-deep secondary.

**H2. The half-mission gate is statistically brittle and appears tuned to Kepler-1541 b.**  
`SEC_HALF_CUT=3.0` at `:1024`, applied at `:1079`. Kepler-1541 b has `sec_half_min=3.24`, clearing it by only \(0.24\sigma\) (8%); its scan, 2.42, does not confirm and its scaled significance is \(7.16/\sqrt{13.529}=1.95\). No sweep or independent EB/planet validation is supplied. A genuine EB just below the discontinuity passes:
```python
dict(BASE, depth_ppm=1000, sec_depth_ppm=300, sec_sig=6,
     null_chi2red=25, sec_sig_scan=4.0, sec_scan_cut=4.49,
     sec_half_min=2.95, sec_phase=0.37)
```
Result: pass. The same concern applies at `sec_half_min=2.9`, which the new test explicitly expects to pass.

### Medium

**M1. Finding 2 remains unfixed for re-scored v2.5 rows.**  
If `odd_even_p_emp` is absent/NaN but `odd_even_sig_emp` is finite, lines `:1055-1059` restore \(t\ge3\), without using the available dof if present.
```python
dict(BASE, odd_even_sig=1.0, odd_even_sig_emp=3.5,
     odd_even_dof_emp=2.0, odd_even_p_emp=np.nan)
```
Result: `odd-even`, although \(p(3.5,2)\approx0.071\). More generally, verdict never recomputes \(p\) from stored \(t\)+dof.

**M2. Partial secondary columns are not defaulted.**  
Line `:1079` uses the row’s `sec_scan_cut`, rather than falling back to the global floor. Thus:
```python
dict(BASE, depth_ppm=1000, sec_depth_ppm=400, sec_sig=20,
     null_chi2red=100, sec_sig_scan=6.0, sec_scan_cut=np.nan,
     sec_half_min=np.nan)
```
Result: pass, even though scan significance 6 exceeds the normal global cut family. Older-row handling works only when both confirmation routes are absent, not when columns are partially present.

**M3. Welch/p-value helpers have unguarded dof edge cases.**  
`welch_dof(1.0, 0.0, 1.0, 0.0)` raises `ZeroDivisionError` at `:979-981`. `welch_dof(0,1,0,1)` returns `inf` because the denominator is zero at `:981`. `two_sided_p(3.0, np.nan)` returns the normal-tail value at `:984-986`, silently treating unknown dof as infinite dof; dof \(=0\) produces NaN rather than a defined fallback. These paths are currently mostly masked inside `vet()` by the error floor and NaN empirical statistic, but the exported helpers and inconsistent rows are unsafe.

**M4. An empty odd/even class silently disables the veto.**  
`wm_emp` returns NaN for \(n<2\) at `:679`, while the ordinary class mean can also be NaN for an empty class at `:669-674`. Verdict then evaluates `NaN >= 3` as false at `:1060`, with no odd/even-indeterminate warning.
```python
dict(BASE, odd_even_sig=np.nan, odd_even_sig_emp=np.nan,
     odd_even_p_emp=np.nan)
```
Result: pass with no named indeterminate test. This can arise when retained transit numbers all have one parity.

### Low

**L1. Written-row rounding can flip both new thresholds on re-scoring.**  
`odd_even_p_emp` is rounded to three significant figures at `:1006-1009`; a true \(p=0.00265\) becomes `0.0027`, which is not \(<0.0026998\) at `:1055-1056`. `sec_half_min` is rounded to two decimals at `:997`; 2.996 becomes 3.00 and can activate the gate at `:1079`. Main-run verdicts occur before rounding, so this affects CSV re-scoring.

**L2. The \(n<2\) dof sentinel is semantically wrong.**  
Line `:679` returns `np.inf` dof, documented as “known error,” together with a NaN error. It is presently masked because the empirical statistic becomes NaN at `:688-696`, but any future caller that uses the returned dof independently will treat an unestimated class as exactly known.

## (c) Would the new tests catch regressions?

Only partly:

- Secondary tests cover clean finite scan/half values, the two named examples, both-columns-missing old rows, and `kb-secondary`; they do **not** cover NaN, infinity, partially missing columns, missing `sec_scan_cut`, an EB generated through `vet()`, or any half-cut sensitivity beyond 3.0 versus 2.9.
- Odd/even verdict tests hand-supply mutually consistent \(t\), dof and \(p\). They do not test recomputation from dof, inconsistent/partial columns, empty classes, zero variance, dof 0/NaN, or \(t/\text{dof}=\infty\). The v2.5-row test explicitly enshrines the old \(t\ge3\) fallback, so it would not catch M1.
- The calibration simulation duplicates `wm_emp`’s logic inline rather than exercising `vet()`’s implementation; a change inside `wm_emp` could therefore go unnoticed.
- `test_v26_odd_even_columns_from_vet` makes its key \(p\)-value assertions conditional on the empirical value being finite, so the important one-event/NaN branch can pass vacuously.
- `kb-secondary` tests cover raw/scaled/gated basics, but not tier, NaN significance, partial gated columns, or occultation interaction.
