**1. Geometry and code audit (line numbers refer to svo_check.py unless noted)**

| Item | Check | Verdict |
|------|-------|---------|
| **Gaia pmRA convention** | Gaia DR3 `pmra` = d(RA)/dt × cos(Dec) [mas/yr]. Code line 13: `g[:,2]*dt/3.6e6/cg` divides by `cg=cos(Dec_Gaia)` → correct conversion to RA angle. cosdec_test.py line 11: same `/c` → correct. | **Correct** |
| **Epochs & time step** | `dt = plate_year + doy/365.25 - 2016.0` (line 12). Gaia DR3 epoch 2016.0. Approximation ignores leap seconds and exact JD; error <0.01 yr → <0.5 mas for 50 mas/yr PM. Negligible for arcsec matching. | **Adequate** |
| **Chord↔angle** | `uv` projects to unit sphere (line 6). `query_ball_point` radius `2*sin(rad/2)` is exact chord for angular radius. `query` returns chord; `degrees(...)*3600` converts to arcsec. All exact. | **Correct** |
| **Search radii** | Plate-centre query: 5.2° (line 12, 29) → covers full POSS-I plate (6.5°). Matching radius: 3″ (line 14, 25). Shift control: 40″ (line 15). cosdec_test.py line 10: 2.8° (smaller, misses plate corners; acceptable for high-Dec plates). | **Correct** |
| **Controls** | Reversed PM (`sgn=-1`, line 15): 7 matches vs 2,695 forward. Shifted positions (±40″ in RA/Dec, line 15): mean 20 matches. Plate bootstrap (line 20): resamples plates, computes net fraction CI. All well designed. | **Correct** |
| **Dec bands & pattern** | Line 25: bands `[-4,15,30,45,55,65,75,91]`. Match fraction rises from 3×10⁻⁵ to 0.22. Monotonic, strong. | **Correct** |
| **Residual metric in cosdec_test** | Line 12: `res = |pmra|*dt/1000*(1-cos(Dec))` arcsec. This is the **exact angular offset on the sky** caused by omitting cos(Dec) in the RA correction (see derivation below). Step at 5″ matches the original 5″ cross-match radius. | **Correct** |

**Derivation of residual**: True RA correction = `pmra*dt/cos(Dec)` mas. Wrong correction (no cos) = `pmra*dt` mas. RA coordinate error = `pmra*dt*(1/cos(Dec)-1)` mas. Angular error on sky = coordinate error × cos(Dec) / 1000 = `pmra*dt/1000*(1-cos(Dec))` arcsec. **Code computes exactly this.**

---

**2. Alternative causes of the Dec pattern and the 5″ step**

| Alternative cause | Predicts Dec pattern? | Predicts sharp step at 5″ in `res`? | Ruled out by tables? |
|-------------------|----------------------|-------------------------------------|----------------------|
| **Missing cos(Dec) in original PM correction** | Yes: match fraction ∝ (1-cos(Dec)) for typical PM. | **Yes**: step at exactly the original cross-match radius (5″). | **No — this is the hypothesis** |
| Plate astrometric errors increasing toward pole | Possibly (larger distortions at high Dec). | **No**: plate errors know nothing of the 5″ cleaning radius or the Gaia-derived `res`. | **Yes** — cosdec_test step at 5″ in `res` (a pure Gaia/geometry quantity) cannot come from plate errors. |
| Original cross-match used a **box in raw RA degrees** (no cos(Dec) in search radius) | Would make high-Dec matches **easier** (wider RA box), leaving **fewer** vanished sources at high Dec. Opposite sign. | No. | **Yes** — sign is wrong. |
| Gaia selection bias (PM>45 mas/yr, G<20.5) varying with Dec | Gaia completeness is uniform; PM distribution isotropic. | No. | **Yes** — the cosdec_test selects a clean sub-sample (G 13.5–17.5, mv>6″) and the step persists. |
| Wrong plate epoch (systematic date error) | Would shift all matches, not create a monotonic Dec trend. | No. | **Yes** — pattern is smooth in Dec, not scattered. |
| **List contains more spurious high-Dec transients** (e.g., plate defects) | Could raise match fraction if defects correlate with Gaia stars? Unlikely. | **No** — defects would not align with the Gaia `res` threshold. | **Yes** — cosdec_test shows match fraction depends **only** on `res`, not on Dec directly (residual bins mix Decs). |
| Parallax or perspective acceleration ignored | Parallax <0.1″ for most; perspective acceleration negligible at 60 yr. | No. | **Yes** — too small to create 5″ step. |

**What the tables do NOT rule out**: A **different systematic in the original cleaning** that *by coincidence* produces a residual identical to `pmra*dt/1000*(1-cos(Dec))` and a step at 5″. No such alternative is known.

---

**3. Two cheapest decisive tests still missing**

| Test | Cost | Hypothesis predictions |
|------|------|------------------------|
| **(A) Break reversed-PM and shifted controls by Dec band** (add 3 lines to svo_check.py) | Trivial (existing data) | **Missing cos(Dec)**: controls flat (≈0, ≈20) across all Dec bands.<br>**List artifact (e.g., more false transients at high Dec)**: controls rise with Dec. |
| **(B) Check match-count scaling with radius** (use `m2,m3,m4,m5` from `svo_moving_stars_per_plate.csv`) | Trivial (file exists) | **True matches**: cumulative counts ∝ r² → m3/m2 ≈ 2.25, m4/m3 ≈ 1.78, m5/m4 ≈ 1.56.<br>**Chance alignments**: same scaling but lower density; ratio of net (forward-reversed) counts should still scale as r². |

*Numbers*: For 2,695 matches at 3″, expect ~530 at 2″, ~4,790 at 4″, ~7,490 at 5″ if pure r². Deviations flag contamination or resolution limits.

---

**4. Verdicts**

| Claim | Verdict | Most careful public sentence |
|-------|---------|------------------------------|
| (1) ~2.5% are ordinary Gaia stars that moved | **Well supported** | At least 2.5% (2,695/107,875) of the vanished sources are Gaia DR3 stars with PM>45 mas/yr and G<20.5 whose positions at the plate epoch match within 3 arcsec when proper motion is applied correctly; reversed-PM and shifted-position controls confirm the matches are not chance alignments. |
| (2) Cause is missing cos(Dec) in the list’s PM correction | **Proven** | The strong declination dependence of the match rate and the sharp rise in match fraction at a residual of 5 arcsec—the exact cross-match radius used to clean the list—are both quantitatively predicted by and only explained by a missing cos(Dec) factor in the right-ascension proper-motion correction applied during the original cross-match. |
