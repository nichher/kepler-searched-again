## 1. Geometry and code audit

- **`uv` (svo_check.py:6, cosdec_test.py:5): correct.** Unit vectors on the sphere; RA/Dec in degrees. This is the right geometry for both hemispheres and near the pole.
- **Gaia `pmra` convention: Gaia DR3 `pmra` is \(\mu_{\alpha*}=\cos\delta\,d\alpha/dt\), already including the \(\cos\delta\).** Therefore converting to an RA-coordinate change requires **division by \(\cos\delta\)**.  
  - svo_check.py:13 and :29 do divide by `cg`/`cos(radians(q[:,1]))`. Correct.  
  - cosdec_test.py:11 divides by `c` in the propagation. Correct.  
  - Thus the claim that **these** scripts omit \(\cos\delta\) is false. The claim can only be about the external list’s undocumented processing.
- **Epoch and sign (svo_check.py:12, :29; cosdec_test.py:10): correct sign.** \(dt=t_{\rm plate}-2016\); adding \(\mathrm{pm}\times dt\) moves Gaia back to the plate date; `sgn=-1` is the correct reversed-motion control.  
  - The epoch calculation `year + dayofyear/365.25` ignores time of day and leap-year details, at \(\lesssim0.003\) yr. At ordinary high PM that is \(\lesssim0.01\)–\(0.03\) arcsec; irrelevant to a 3–5 arcsec argument. No assert that all `ut_observation` values within a plate agree; minor.
- **Chord-to-angle conversion (svo_check.py:12, :13; cosdec_test.py:10, :11):**  
  - Query radii use `2*sin(theta/2)`: correct chord radius for 5.2° and 2.8°.  
  - Nearest-neighbour distance is converted as `degrees(chord)*3600`, i.e. treating chord as angle. The error is \(\theta^3/24\): \(<3\times10^{-11}\) arcsec at 3 arcsec and \(<10^{-7}\) arcsec at 40 arcsec. Negligible; not a bug at these thresholds.
- **Radii and filters:**  
  - Main search ball 5.2° around plate centre (svo_check.py:12) is plausible for POSS-I field plus PM margin, but the code does not document or verify the plate half-diagonal or check that every transient is within the ball.  
  - Thresholds 2/3/4/5 arcsec (svo_check.py:10, :16) are explicit.  
  - cosdec_test uses a 2.8° central disk (cosdec_test.py:10), G=13.5–17.5 and moved \(>6\) arcsec (:11). That is a different sample from the main 2.5% calculation; do not equate them without saying so.  
  - Docstring svo_check.py:3 advertises `PM>45 mas/yr, G<20.5`, but lines 8–13 contain **no such cuts**. Unless `g_*.csv` were prefiltered externally, that advertised selection is unproven.  
  - cosdec_test.py:7 filters files by `float(f.split('_')[-2])>=26`; opaque file-name dependence. Must be verified that this really selects the needed Dec band.
- **Controls (svo_check.py:15):** Reversed PM is a good sign/static control. The four ±40 arcsec shifted positions use correct local RA scaling (`dx/3600/cd`) and are reasonable random-match controls. Weakness: only four fixed shifts, no per-Dec controls, and the bootstrap net uses `m-rev` only, not shifted background. Overall difference is tiny: shifted 20/107875 = 0.0185%, reversed 7/107875 = 0.0065%.
- **Bootstrap (svo_check.py:18–21):** Resamples plates, not individual entries: correct cluster level. But no CI is in the supplied tables, and there is no per-band bootstrap. The net number is nevertheless arithmetic: \((2695-7)/107875=2.49\%\).
- **Line 29–32:** `mv` uses \(\sqrt{pmra^2+pmdec^2}\times|dt|/1000\): correct on-sky total PM. `ra_share` (:30) is a decisive diagnostic but its output is not in the supplied tables. Line32 uses a fixed 60.6 yr and is only rough; cosdec_test uses actual `dt`. The residual formula \(|pmra|\,dt(1-\cos\delta)\) is correct for omitting the \(1/\cos\delta\) in RA: coordinate error is \(1/\cos\delta-1\), whose sky projection is \(1-\cos\delta\).
- **cosdec_test `inl` (cosdec_test.py:11):** predicting Gaia back with the correct \(\cos\delta\) and requiring any list position within 3 arcsec is correct. It does not enforce one-to-one matching; duplicate Gaia/list matches could inflate counts, but density is low. No uniqueness check.
- **Declination table (pm_tables.txt:2–9):** matched fraction is not uniform: `(-4,15]` 1/32087; `(75,91]` 885/3944 = 22.4%. The global 2.5% is an average dominated by low-Dec list entries.
- **cosdec table (pm_tables.txt:11–21):** zero in `(2,4]` (0/12134), 2/1577 in `(4,4.5]`, 57/1284 in `(4.5,5]`, 185/967 in `(5,5.5]`, 255/716 in `(5.5,6]`, 685/1508 in `(6,8]`. Sharp step near 5 in \(|pmra|dt(1-\cos\delta)\), saturating near 45–48%, not 100%.

## 2. Alternatives

| Alternative | Status from supplied tables |
|---|---|
| Chance/static Gaia coincidences | **Overall ruled out:** 2695 matches vs 7 reversed and 20 shifted. Not ruled out per Dec band; no per-band controls supplied. |
| No PM correction or wrong PM sign in list | **Ruled out:** selected stars have total motion \(>6\) arcsec; if PM were ignored or reversed, they should survive across all residual bins, not be absent below 4 arcsec (0/24731 and 0/12134). |
| Omission of \(1/\cos\delta\) in RA only | **Fits:** residual exactly \(|pmra|dt(1-\cos\delta)\); step at 5; Dec dependence; controls clean. Strongest explanation. |
| Different epoch/wrong \(dt\) | **Not ruled out** by aggregate table. A J2000-like 16-yr epoch error gives residual \(\approx0.267\,mv\) in both RA and Dec, i.e. a step in total motion near \(mv\approx18.7\) arcsec, not in \(|pmra|dt(1-\cos\delta)\). The fixed-motion test (cosdec_test.py:14) output is missing; `ra_share` output is missing. |
| Raw-RA-coordinate search radius / missing RA projection in the list’s matching tolerance | **Partly disfavored, not killed.** Combined with omitted cos, the transition would be at residual \(\approx5\cos\delta\): \(<1.3\) arcsec above \(+75^\circ\), 1.3–2.1 at 65–75, 2.1–2.9 at 55–65, 2.9–3.5 at 45–55, 3.5–4.3 at 30–45. The zero in `(2,4]` and 0/24731 below 2 argues against it, but the table is not split by Dec. A raw-RA radius alone cannot explain the residual step unless another error is present. |
| Selection effect from the `>6 arcsec` cut | **Not ruled out.** At low Dec, omitted cos requires much larger total motion to exceed 5 arcsec residual; the \(>6\) cut biases the sample toward high Dec. The missing `B=A[A.mv.between(12,20)]` output (cosdec_test.py:14) is exactly the control needed. |
| G magnitude/Gaia completeness | **Not ruled out.** Main sample has no explicit G cut; cosdec sample is 13.5–17.5; no G histogram of matched vs controls. Crowding/Gaia quality varies with Galactic latitude/Dec. |
| List candidate selection/probability/artifact filter | **Not ruled out.** `prob` table from svo_check.py:22 is absent; candidate acceptance could vary with Dec or with high-PM defects. |
| Real high-PM population or Galactic-latitude density | **Not ruled out by Dec table alone;** controls are not band-decomposed. But a real population cannot by itself make the sharp step in the *cos-omission residual* variable; it only explains part of the raw Dec increase. |
| Plate-scale/distortion/astrometric errors near the pole | **Not ruled out.** No per-plate residual maps, field-star astrometry, or plate-centre checks. These can generate Dec trends, though not naturally a 5-arcsec step in \(pmra(1-\cos\delta)\). |
| Any generic 5-arcsec cleaning cutoff | **Not by itself unique.** The step shows the list retained stars when some applied residual exceeded ~5 arcsec. Component/epoch tests are what identify the residual as RA-cos. |

## 3. Cheapest decisive missing tests

1. **Report the already-coded fixed-motion control and split by proper-motion direction** (cosdec_test.py:14; svo_check.py:30). Take G 13.5–17.5, total motion 12–20 arcsec, Dec \(>60^\circ\), split on \(|pmra|/mv\).  
   - Omitted-cos predicts survival threshold \(r>5/(mv(1-\cos\delta))\): for \(\delta\simeq65^\circ\), \(r\approx0.43\)–\(0.72\) over \(mv=12\)–20 arcsec; for \(75^\circ\), \(r\approx0.34\)–\(0.56\). Thus high-\(r\) stars should be present at roughly the 45% saturation level, low-\(r\) stars near zero.  
   - Wrong epoch predicts dependence on total \(mv\), not \(r\): J2000 would only turn on above \(mv\approx18.7\) arcsec, equally for pmRA- and pmDec-dominated stars.  
   - No-PM/wrong-sign predicts roughly 45% presence across all \(r\).  
2. **Dec-split the residual table** (same stars, bands 30–45, 45–55, 55–65, 65–75, \(>75\)).  
   - Omitted-cos: transition at residual \(\approx5.0\) arcsec in every band; near-zero below 4.  
   - Raw-RA tolerance plus omitted cos: transition at \(5\cos\delta\), from 4.3 arcsec at 30–45 down to 1.3 arcsec at \(>75\); should produce survivors in the `(2,4]` bin, especially near the pole. The aggregate 0/12134 in `(2,4]` already makes this unlikely.  
   - Wrong epoch: transition in total motion at \(5/|1-k|\) (18.7 arcsec for J2000), independent of the cos-omission residual.  
3. **Per-band controls and uniqueness/G check:** matched, reversed, shifted, and RA-share by the same Dec bands, one-to-one matching, and G histograms.  
   - Omitted-cos: high-Dec matched/reversed ratio remains huge; median RA share above the isotropic ~0.707, rising with Dec; matched G distribution equals all high-PM Gaia after the residual \(>5\) cut.  
   - Crowding/G/list-selection: RA share stays ~0.7; shifted/reversed share rises with the same bands; matched G distribution skews to the selection-limited range.

## 4. Verdicts

- **Claim (1): well supported as a net fraction, not as a uniform population.** \((2695-7)/107875=2.49\%\) net, with chance/static controls tiny; but it is 22.4% above \(+75^\circ\) and effectively zero near the equator, “ordinary”/G-cut is unverified, and no uniqueness check.
- **Claim (2): well supported, not proven.** The sharp 5-arcsec step in \(|pmra|dt(1-\cos\delta)\) is a strong smoking gun, but the external list code is absent and epoch/raw-RA/\(>6\) selection alternatives are not fully excluded by the supplied tables.

**Most careful public sentence:** “Back-propagating Gaia DR3 proper motions with the correct \(\cos\delta\) convention and subtracting reversed/shifted controls leaves 2,688 net matches, 2.49% of the 107,875-entry list, but the match rate rises from essentially zero near the equator to 22% above \(+75^\circ\), and the list’s retention of high-proper-motion stars shows a sharp 5-arcsec step in \(|pmra|\Delta t(1-\cos\delta)\), a pattern strongly consistent with—but not yet proof of—an RA proper-motion correction that omitted the \(1/\cos\delta\) factor.”
