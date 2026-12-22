## 1. Geometry and code audit

Correct means correct. The important parts survive.

### `svo_check.py`

- **Gaia `pmRA` convention:** Gaia DR3 `pmra` is already \(\mu_{\alpha*}=\mu_\alpha\cos\delta\). Therefore coordinate displacement is \(\Delta\alpha=\mu_{\alpha*}\Delta t/\cos\delta\). Line 13 divides by `cg=np.cos(...)`. **Correct.** Dividing again, or not dividing, would be wrong.
- **Line 6:** unit-vector construction is correct, including RA wrap through the trigonometric functions.
- **Line 12:** plate-centre preselection uses chord \(2\sin(5.2^\circ/2)\). Correct for `cKDTree`.
- **Line 13:** back-propagation is
  \[
  \alpha+\mu_{\alpha*}\Delta t/(3.6\times10^6\cos\delta),\qquad
  \delta+\mu_\delta\Delta t/3.6\times10^6 .
  \]
  Mas-to-degree conversion correct. Gaia DR3 epoch 2016.0 and plate epoch \(\Delta t<0\) are used with the right sign.
- **Line 13 separation:** it converts chord directly with `degrees(chord)*3600`, instead of \(2\arcsin(c/2)\). Sloppy formulation, numerically irrelevant at \(3\!-\!5''\): relative error \(<10^{-10}\).
- **Shifted control, line 13:** RA shift is divided by \(\cos\delta\), Dec shift is not. Correct for a \(40''\) on-sky shift.
- **Line 15:** reversed-PM control is valid. It produces positions unrelated to the plate positions while retaining the same stellar density and PM distribution.
- **Lines 18–21:** plate bootstrap is the right resampling unit; entries on a plate are not independent. It bootstraps \(m-\mathrm{rev}\), not the shifted control. Fine. Its interval is not reproduced in the supplied tables, so its numerical width cannot be audited here.
- **Line 29:** `hypot(pmra,pmdec)` is the true angular PM because `pmra` is already \(\mu_{\alpha*}\). Correct.
- **Lines 31–32:** residual formula is right:
  \[
  r=|\mu_{\alpha*}\Delta t|(1-\cos\delta)
  \]
  in arcsec, because the erroneous and correct positions differ in RA coordinate by \(\mu_{\alpha*}\Delta t(1/\cos\delta-1)\), and multiplication by \(\cos\delta\) converts that to sky separation. But hard-coding \(60.6\) yr instead of each plate’s \(|\Delta t|\) is sloppy; real POSS-I baselines are roughly 58–67 yr. That biases the line-32 diagnostic by several per cent. It does **not** affect `cosdec_test.py`, which uses the per-plate `dt`.
- **Unverifiable from the scripts:** the asserted Gaia download cuts \( \mathrm{PM}>45\) mas/yr, \(G<20.5\), and the CSV column order. Lines 8 and 13 merely assume columns are RA, Dec, pmRA, pmDec, \(G\). If the download lied, everything falls. Assuming normal Gaia CSV output, there is no visible bug capable of manufacturing 2,695 matches.

### `cosdec_test.py`

- **Lines 10–11:** stars are moved to plate epoch correctly, including division by \(\cos\delta\); `mv=hypot(pmra,pmdec)*abs(dt)/1000` is total angular motion in arcsec.
- **Line 12:** `res=abs(pmra*dt/1000)*(1-c)` is exactly the sky residual from applying \(\mu_{\alpha*}\Delta t\) as though it were a coordinate RA displacement without the \(1/\cos\delta\).
- **Line 11:** presence means a listed transient lies within \(3''\) of the correctly propagated star. Correct target.
- **Line 7:** `float(f.split('_')[-2])>=26` is opaque filename parsing. Unauditable without the download manifest. It does not by itself create a residual-dependent step.
- **Line 14:** the crucial \(12\!-\!20''\) fixed-motion subset is computed but its numerical result is **absent from `pm_tables.txt`**. You do not get credit for a control you did not show.

Result arithmetic: \(2695/107875=2.498\%\). Reversed PM gives 7 matches; shifted positions give about 20. Chance alignment is dead as an explanation.

## 2. Alternatives: ruled out or not

The declination table alone proves almost nothing about mechanism. The residual table is much stronger, but it is aggregated over Dec, motion direction, and total motion, so several confounders remain formally alive.

| Alternative | Prediction | Status from supplied tables |
|---|---|---|
| **No PM correction at all** | Every selected star with \(mv>6''\) should survive at roughly the plateau rate, independent of `res`. | **Ruled out.** \(0/24{,}731\) at \(r<2''\) and \(0/12{,}134\) at \(2\!-\!4''\), versus \(\sim45\%\) at \(r>6''\). |
| **Wrong epoch / partial propagation** | Survival is governed by error fraction times total motion, RA and Dec alike. Dec-dominated stars should survive when their total residual exceeds \(5''\). | **Strongly disfavoured, not formally killed without the missing fixed-\(mv\) table.** The shown \(mv>6''\) cut still permits heterogeneous total residuals. |
| **Only Dec corrected / RA motion ignored** | Residual is \(|\mu_{\alpha*}\Delta t|\), not \(|\mu_{\alpha*}\Delta t|(1-\cos\delta)\); threshold in `res` shifts downward with Dec and smears. | **Disfavoured by a step near \(r=5''\), not excluded.** Needs Dec stratification. |
| **Cos multiplied instead of divided, or divided twice** | Different residual, e.g. \(|\mu_{\alpha*}\Delta t|(1/\cos\delta-\cos\delta)\) for multiply-instead-of-divide. | **Not excluded by aggregate bins.** The observed location favours the stated \((1-\cos\delta)\) form, but Dec-resolved thresholds are required. |
| **Search radius applied in raw RA degrees / effective radius \(\propto\cos\delta\)** | More cleaning failures at high Dec, independent of a star’s PM direction or `res` at fixed Dec. | **Not ruled out.** High `res` selects high Dec and RA-dominated movers. |
| **Plate astrometry or scale errors increasing toward the pole** | Again: high-Dec stars survive regardless of `res` at fixed Dec; should also vary with plate radius/position. The \(2.8^\circ\) central cut in `cosdec_test.py` weakens an edge-effect version but not a Dec-systematic version. | **Not ruled out.** This is the main surviving confounder. |
| **Selection in \(G=13.5\!-\!17.5\), \(mv>6''\)** | Could correlate survival with brightness, distance, PM, Dec and direction. It cannot plausibly produce exactly \(0/36{,}865\) below \(4''\) by itself, but the bins are not exchangeable populations. | **Not fully controlled.** The unreported \(12\!-\!20''\) subset was the right idea. Its numbers are missing. |
| **Colleague’s own matching bug** | Would have to create real \(3''\) coincidences with correctly back-propagated stars while reversed PM gives 7. | **Ruled out**, subject to the unseen Gaia files. His geometry is not the bug. |
| **Authors used a different catalogue epoch, e.g. DR2 vs DR3** | Sub-year epoch differences give sub-arcsec residuals for almost all stars; no \(5''\) RA-specific threshold. | **Effectively ruled out as the main cause.** |
| **Parallax, refraction, ordinary plate noise** | Arcsec-scale at most in aggregate, no \((1-\cos\delta)|\mu_{\alpha*}|\) law and no \(5''\) cliff. | **Ruled out as the main cause.** |

Also note the step is not a knife edge at exactly \(5''\): \(0.13\%\) at \(4\!-\!4.5''\), \(4.4\%\) at \(4.5\!-\!5''\), \(19.1\%\) at \(5\!-\!5.5''\), \(35.6\%\) at \(5.5\!-\!6''\), then \(\sim41\!-\!48\%\). That is consistent with a nominal \(5''\) cut convolved with \(\sim0.5\!-\!1''\) position/propagation scatter, or with modest heterogeneity in the authors’ matching. Do not claim an exact \(5.00''\) forensic fingerprint.

## 3. Cheapest decisive tests still missing

1. **Dec \(\times\) residual table, with total motion fixed.** Re-run `cosdec_test.py` for Dec \(30\!-\!45,45\!-\!60,60\!-\!75,75\!-\!90\), \(mv=12\!-\!20''\), fine \(r\) bins.  
   - Missing-\(\cos\delta\): in **every** Dec band, \(\approx0\%\) present for \(r<4.5''\), rising through \(5''\), \(\approx45\%\) for \(r>6''\).  
   - Pole astrometry/raw-RA radius: at fixed Dec, high rate even for \(r<2''\), especially at \(65\!-\!90^\circ\); no universal \(r=5''\) step.  
   - Wrong epoch: step follows \(f\cdot mv\) and Dec-dominated stars, not \(r\).

2. **Sham-residual controls.** Repeat the identical grouping with \(r_{\rm sham}=|\mu_\delta\Delta t|(1-\cos\delta)\), and with pmRA shuffled between stars on the same plate.  
   - Missing-\(\cos\delta\) in RA: sham curves are flat, roughly the local background, with no \(5''\) step.  
   - A Dec/pole confounder: the Dec sham, being also Dec-loaded, can mimic part of the rise.

3. **Direct two-position test for the 2,695 matches.** For each, publish separation to the correctly propagated position, separation to the no-\(\cos\delta\) position, and \(r\).  
   - Prediction: correct separations cluster \(<3''\) by construction, but the independent check is that no-\(\cos\delta\) separations are \(>5''\) for essentially all high-Dec matches and track \(r\) one-to-one. Alternative astrometric failure predicts no such one-to-one RA-only displacement. This is nearly free and embarrasses you if skipped.

## 4. Verdicts

- **Claim (1): Proven** — 2,695/107,875 \(=2.50\%\) are matched within \(3''\) by correctly back-propagated Gaia stars, against 7 reversed-PM and \(\sim20\) shifted controls; this is an entry fraction and, given the PM/magnitude download cuts, best read as at least about \(2.5\%\), assuming the unseen Gaia files are as described.
- **Claim (2): Well supported, not proven** — the \(0\%\)-to-\(\sim45\%\) transition as the missing-\(\cos\delta\) RA residual crosses \(\sim5''\) is exactly the expected signature, but Dec-stratified and fixed-motion numbers were not supplied, so pole-dependent cleaning failures remain a formal confounder.

Most careful public sentence: **“At least 2,695 entries (2.50%) coincide within \(3''\) with Gaia DR3 stars propagated back to the plate epochs, and the probability that such a star appears in the list rises from zero below a \(4''\) missing-\(\cos(\mathrm{Dec})\) RA residual to about 45% above \(6''\), strongly suggesting that the catalogue’s proper-motion cleaning omitted the \(\cos(\mathrm{Dec})\) factor in right ascension.”**
