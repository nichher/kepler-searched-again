# RULES for alien tests A and B. Frozen 25 Dec 2026, before any test code was written or run.

Seen before freezing: file lists and headers; the label masks of PHerc0500P2 (shape only, never laid on a scan); the average depth
profile of that fragment over ALL papyrus, without labels; one Scroll 1 ink map by eye (letters about 2.8 mm high, lines 6.3 mm apart).
Not seen: any ink-against-bare number, any classifier score, any letter average.
If a rule has to change later, it goes to DEVIATIONS.md with the reason and with what had been seen; this file stays as it is.

## TEST A: what does ink do to the scan at 9 um?

### A0. Where the labels come from, and what is circular
- The primary segment `PHerc0500P2/segments/20250825181859--1` is an INNER layer. Its label mask is 12 letters painted by hand with a round
  brush. The files name no source, and `provenance.json` is not public. The 2026 paper says infrared photos were used for the first labels of
  this fragment, but a photo cannot show an inner layer. So I take them as: a person's painting over the 2.215 um view or a network
  picture made from it. This is my inference, not a documented fact.
- So 2.215 um is CIRCULAR as evidence that ink exists: a person chose places where that scan showed something. It is only the positive control.
- 4.317 um and 9.362 um are separate scans with their own noise. Noise in the 2.215 um scan cannot create a signal there. What stays: the
  labels pick ink that was VISIBLE at 2.2 um, so the coarse effect is that of visible ink (an upper side for ink in general). Papyrus features that
  fooled the painter would be real in all scans; the shifted labels do not protect against that. Only an outside truth could.
- Replication, same code, same numbers: the 13 other segments that have ink and supervision masks at 2.4 um and a 9 um surface volume:
  PHerc0009B (1; 8.64 um), PHerc0139 (8), PHerc0814 (1), PHerc0841 (3). They are never used to change the rules.

### A1. Inputs
- Target scans: 9.362 um level 0; 4.317 um level 1 (8.634 um along the sheet, full depth); 2.215 um level 2 (8.86 um along the sheet, full
  depth). Along the sheet all are near 9 um; through the sheet each keeps its own step. The 40 GB level 0 is not read.
- Labels: level 2 (about 9 um). Carried to each target grid by a fit made ONLY from the two CT scans (no labels): normalised cross-correlation
  of band-passed depth-averages in tiles of 128 pixels, straight-line (affine) fit with outlier removal. A scan is used if at least 12 tiles stay
  and their spread is under 2 pixels (19 um). Otherwise "not aligned", reported and left out.
- INK = label shrunk by 20 um. BARE = supervised, not ink, 0.3 to 1.0 mm from ink. Everything outside supervision is ignored.
  Pixels with a zero anywhere in their column are left out. Every second pixel in both directions is used.

### A2. Profile
- Two versions, both reported: RAW (depth as rendered) and CENTRED (each column shifted to the local sheet centre: brightest depth within
  +-37 um after smoothing 28 um along and 19 um through the sheet). RAW decides the kill.
- Blocks of 1.87 mm. In each block with at least 50 ink and 50 bare pixels: D_b(z) = mean ink - mean bare. So both share place and fibres.
  D(z) = weighted mean (weight n_i n_b/(n_i+n_b)); standard error from the spread between blocks. t(z) = D/SE. If neighbouring blocks' residuals
  correlate above 0.2, blocks are doubled to 3.74 mm and that result decides.
  200 blocks, as ALIEN.md asked, do not exist in this fragment (2.2 cm2 supervised, about 60 blocks). I accept fewer and rely on the next point.
- Empirical significance: the same statistic, max over depth of |t|, for 400 false label maps: 200 shifted by 1.5 to 12 mm in a random direction,
  100 mirrored + shifted, 100 rotated by 90, 180 or 270 degrees + shifted. At least 70% of the pixels must land on papyrus. Ink and supervision
  move together. False maps may hit real unlabelled ink, which makes this null stricter, not looser. p = (1 + number at least as large)/(1 + number).
- Size is reported as D/sigma, sigma = pixel spread of bare papyrus at that depth.
- KILL A-profile: max |t| below 4 at 9.362 um, or p above 0.01. Alive needs both.

### A3. Shape against brightness
- Patch 15 x 15 pixels (0.14 mm), cut in 5 x 5 cells of 3 x 3 pixels; depth in steps of about 9 um.
- SIX models: BRIGHT (mean of papyrus voxels per cell column, 25 numbers); SHAPE (share of voxels above the air threshold, 25 x depth);
  BOTH; FULL (grey values, 25 x depth); COL3 (grey column, 3 x 3 mean, depth only); COL15 (grey column, 15 x 15 mean, depth only).
  FULL - COL15 and FULL - COL3 = what 3D information beyond one column adds. Air threshold: Otsu's value on all papyrus voxels, no labels.
  Caveat, said now: the scan is smoothed, so a brighter voxel near an edge also moves the edge. SHAPE is not free of brightness. A SHAPE result counts as shape
  only if it also holds with the threshold 10 grey levels lower and higher (2 extra looks).
- Fit: matched filter w = (C + 0.1 I)^-1 (mean ink - mean bare) on standardised features, C = pooled within-class correlation matrix. Same 0.1 for all.
  One non-linear check (boosted trees, default settings) for FULL and SHAPE (2 extra looks).
- Four folds made of 4.2 mm squares; training pixels nearer than 16 pixels to a test square are dropped. Every 4th pixel, at most 40,000 per segment.
- Score: area under the curve (AUC) on held-out INK against BARE, 95% range from resampling the 1.87 mm blocks. Also for all supervised pixels.
- Null: all four folds refitted on false label maps (100 for the primary, 30 for the others) for SHAPE, BRIGHT, FULL.
- KILL A-shape: SHAPE AUC below 0.60 at 9.362 um AND at 4.317 um. Between: below 0.60 at 9.362 but above at 4.317 = "lost by the coarse scan".
  A model counts as working only if it beats the 95% point of its own null.
- Published networks: AUC of the team's pictures on the same pixels. PHerc0500P2 has only a 2.215 um network picture (circular). The 9 um networks
  exist for PHerc0009B and PHerc0841; they may have been trained on these very labels, so they are an upper comparison, not a fair race.

### A4. One fingerprint or many?
- Transfer: train on all scrolls but one at 9 um, test on that one (features standardised per segment), FULL, SHAPE, BRIGHT; test segment as is and turned
  over in depth (2 looks, both shown). "Common fingerprint" = left-out AUC above 0.60 in at least 3 of the 5 scrolls, same orientation as labelled.
- Replication of A2: number of the 13 segments with p at or below 0.01 and the same sign as the primary at the primary's strongest depth.

### Meaning
| Outcome | Meaning |
| :-- | :-- |
| 2.215 um profile not alive | code, labels or alignment wrong: stop, claim nothing |
| 9.362 um alive, at least 7 of 13 replicate | ink leaves a measurable mark in the Grand Prize setting; report its size; D and E may start |
| alive only in PHerc0500P2 | one fragment; D and E do not start |
| not alive | dead at 9 um for this much ink; the upper limit 4 SE/sigma is the result |
Looks in A: 14 segments, 2 profile versions, 6 models + 4 extra. Only RAW at 9.362 um and SHAPE at 9.362 um on the primary decide.

## TEST B: letter averages from Scroll 1 ink pictures

### B0. Input and circularity
- Public ink pictures `*-2.4um-...-20260417190342-...-ds8.jpg` of the 25 windings `20260623*` that have one (not the "_jordi" copies). Made by a network whose view
  is smaller than a letter, so letter shapes in it are not put there by a language or letter prior. Ink = grey above 128. Pixel for scoring: 0.1536 mm.
- Segments go alternately, in file order, to half 1 and half 2. The halves are clustered alone and never see each other.

### B1. Lines and windows
- Lines: brightness times exp(-2 pi i f y), smoothed 15 mm along and 10 mm across the lines, gives a local line phase; f = strongest mean power between 5.5 and 7.5 mm
  per segment. Smoothing along the line uses the finding that neighbouring columns share line positions. Lines are found from the SAME degraded picture that is averaged (blind).
- Window 28 x 28 pixels (4.3 mm; 0.68 line spacing, not the 1.2 of ALIEN.md: 1.2 would hold two to three letters), soft round mask,
  step 9 pixels along the line. At least 90% of the window on papyrus.
- MAIN selection, on the clean picture: 6 to 45% ink and at least half of it in connected pieces 1.5 mm or longer. It makes the control "read text". An unread
  scroll cannot be selected so; the run ALL (no selection) says what is lost. Same selection for between-line windows. At most 24,000 windows per half.

### B2. Averaging
- 40 groups, 20 rounds, shifts up to +-9 pixels along and +-4 across. Start: averages of 200 random windows. Score: masked normalised correlation with the group
  average. NO letter pictures anywhere before B4. Group averages leave out members whose aligned centre is within 9 pixels of a better one of the same group.

### B3. Handedness without letters (the main statistic)
- H = member-weighted mean over groups of half 1 of [best match among half 2's averages - best match among half 2's averages MIRRORED left-right], and the same from half 2;
  mean of both. Matches allow +-5 pixel shifts. Text with one-handed letters gives H > 0.
- Null RM: the same text, every WINDOW mirrored with chance 1/2, 12 draws. It keeps letters, ink, lines and spectrum and removes only handedness. Sigma_H = (H - mean RM)/sd RM.
- Null SCR: the picture with random phases and the same power spectrum, same window places (3 draws). Null GAP: windows halfway between lines (2 draws). Known leak: tops and feet
  of letters reach into the gap windows, so GAP need not be zero; it must stay below half of the text's H. Control MIR: whole picture mirrored, must give the same H as the text.
- R = mean best match between halves (agreement of independent averages); compared with SCR. Real runs: 3 starts; the middle H decides.

### B4. Letters, only afterwards
- 24 stick-figure capitals of the book hand (round E, S and omega), 6 sizes each. For each letter: the half-1 group that fits best is chosen; its closest half-2 group is found by
  picture likeness alone; THAT half-2 average is scored (best fit of the letter, minus best fit of its mirror image). And the reverse.
- RECOGNISED: held-out fit at least 0.60, the letter is among the best 3 of 24 for that average, and the fit is above the 95% point of the fit of the same letter in SCR and RM-free nulls (SCR + GAP).
- Eight commonest: Α Ε Ο Ι Ν Τ Σ Η. One-handed seven: Β Γ Ε Κ Ν Ρ Σ. L = mean (letter - mirror) over the seven; sigma_L from the 12 RM draws.

### B5. Weakening and the rival
- Signal s = 2, 1, 0.5, 0.3 (and clean): white noise so that one 0.192 mm cell has (ink - bare)/noise = s. A 2.8 mm letter has about 210 cells.
- RIVAL ROWS: line phase from every other 10 mm stripe, then brightness on the lines minus between them in the stripes left out, divided by its error from blocks.
  Same pictures, all papyrus. It knows nothing of letters.
- KILL B (from ALIEN.md): at s = 0.5 fewer than 5 of the 8 letters recognised, OR sigma_H under 3. (sigma_L is reported, not decisive.)
- KILL B2, only for the claim "a new way to show that writing exists": ROWS reaches 5 sigma at an s where sigma_H does not reach 3. Then averaging is not the detector
  of writing; it could still show WHICH script or hand.
- If clean fails (fewer than 5 of 8, or sigma_H under 3), the method or code does not work on read text, and nothing is said about weak text.
- If SCR or MIR misbehave (SCR |H| above 3 sd of RM; MIR differs by more than 3 sd), B is void until explained.
Looks in B: 5 strengths x (text, ALL at clean and 0.5) ; only text at 0.5 decides.

## Public output
Numbers, tables, average profiles, averages of groups with at least 100 members. No picture or crop of Scroll 1, no window list, no positions, no reading order, no transcription.
