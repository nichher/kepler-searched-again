# RULES for tests C, D and E. Frozen 25 Dec 2026, before any real ink number of these tests was made.

Seen before freezing: file lists, headers and encodings; the label masks' shape and how much of them lies at each height of PHerc0500P2; the mesh; that my own cut of the published
volume along the mesh equals the team's flat volume (match 0.994, scan only); one 0.6 mm chunk each of Scroll 1's ink and written-face volumes (value range and slab thickness only).
Self-tests on made-up data, and a rehearsal of C on the published volume with INVENTED strokes and invented noise. Results of tests A and B were not known to me.
Not seen: any rebuilt volume, any ink-against-bare number, any distance of ink from the face, any gap or thickness. Later changes go to DEVIATIONS_CDE.md with the reason; this file stays.

## TEST C: what does the reconstruction throw away? (PHerc0500P2, 9.362 um, 113 keV)

### C0. The rebuild must be right first
- Tool: ScrollPrize/villa `foundation/vc_tomography` at commit 54e1f07, CPU path, own calibration, published filter chain `paganin(delta_beta=1000)+unsharp(sigma=1.2,coeff=4)`, sharpness weighting
  off (the published volume had none). One change of mine: a faster loop in the CPU backprojection, bit-identical on a made-up sinogram.
- Slab: the 128 slices with most labelled ink; box 1,024 x 640 pixels around the sheet. Shift against the published volume from cubes of 48 (scan only), one smooth shift field, then match
  (normalised correlation) of cubes of 64 at that field, without a further shift per cube.
- PASS: median match 0.95 or more. SIMILAR: 0.90 to 0.95 and at least 0.97 for detail above 40 um; C goes on, every number is then marked "similar volume, not the same".
  Otherwise, or with fewer than 20 cubes: **STOP, no ink number of C is made.**
- The mean of the two half-angle volumes must match the all-angle volume to 0.99 or more; it then stands for "all angles" everywhere else.

### C1. How much of the fine detail is noise?
- Halves: every even and every odd angle (`angle_subset=0/2`, `1/2`). Correlation c of the halves per size of detail (Fourier shells, cubes of 96, soft window, papyrus cubes only); share of
  signal in the all-angle volume = 2c/(1+c). Errors by drawing cubes again.
- This is an UPPER bound: both halves share darks, flats, geometry and the sample's own movement. A LOWER bound is the squared correlation with the separate 2.215 um scan (shift per cube).
  Working the other way: 3,000 views on a field 4,196 pixels wide are few, so each half has streaks the full set has not. They count as noise here. Reported near and far from the axis to show it.
- Meaning, for detail of 25 to 40 um, noise share of the power: **above 30%: denoising can help fine detail. Under 10%: it cannot; the detail is papyrus. Between: at most a small gain.**
- The method is known, and the team's repository has a script for it. New is only the number for this Grand Prize setting, as far as I know.

### C2. Ink effect with less data (thin shell around the sheet, all labelled heights)
- Labels, alignment, ink and bare classes, 1.87 mm blocks (doubled if neighbours correlate above 0.2) and profile exactly as in RULES.md A1 and A2 (same code), RAW profile only.
- Versions: PUB (published, my cut), ALL (mean of halves), H0, H1, NOISE (half their difference), and four other filters made on the finished volume: delta_beta 100, 300, 3000, and 1000
  without sharpening. Allowed because a round filter on every picture equals the same round filter in 3D; used only if a real rebuild with delta_beta 100 matches it to 0.98.
- C2 counts only if PUB is alive as in test A: strongest |t| 4 or more and p 0.01 or less against 400 false label maps. Otherwise "no ink effect to compare".
- Deciding number: error (SE) of the profile with half the angles over that with all, summed over depth. Pure noise gives 1.41, pure papyrus 1.00.
  **KILL: under 1.15 = the papyrus pattern limits, not noise; more dose or denoising will not lift the ink average.** (ALIEN.md had the ratio of t at one depth. Same meaning, but the error
  alone is far steadier; the t ratio is reported beside it.) Gain of a perfect denoiser on this average = 1/sqrt(1 - noise share of the squared error).
- Filters: **KILL: no filter raises the strongest |t| 1.3 times.** Four looks, all shown.
- Also reported, not deciding: noise share between bare pixels after averaging 1 to 15 pixels (a network averages too), and test A's held-out scores (full pattern, shape, brightness, column) per version.
- If parts are missing at the end, the table uses the finished ones (they run in order of ink content) and says how many.

## TESTS D and E (Scroll 1, 2.4 um, 78 keV)

### Blocks
- Cubes of 2.46 mm on a fixed grid. Rank by summed ink in the coarsest level of the public ink volume. Leave out the best 0.5%, draw from the next 4.5% with seed 20261225: 4 from each third of
  the height, at least 4 mm apart, at least 98% inside the scan's mask. 12 blocks. **Fewer than 6 usable blocks: no verdict.**
- Ink = public 3D ink network (student-v12A), 50% or more. Written face = public recto prediction. It is a slab about 40 um thick, not a line; distances count from the slab.
- Circularity, said now: both are networks. If the ink network was taught with labels painted on the recto surface, it may put ink on the recto by habit. D can then miss real ink off the face,
  and a copy on the next sheet (E) would be under-reported. A dent (E) is read from the scan and the face map, not from the ink network, except for WHERE the ink is.

### D. Ink off the written face
- Share of ink voxels more than 48 um from the slab, in connected parts of 30 voxels or more, not counting parts that lie on the smooth continuation of the outer face (within 48 um of its
  plane, face present in at least 5 of 8 directions within 300 um): those are holes in the face map, reported apart.
- Stroke-like: length over stroke width (4 x mean distance to the edge, seen face on), median by mass. ALIEN.md said "length to width"; a whole letter is as wide as long, so the stroke's
  width is used. A round blob gives 1.5.
- **KILL D: share under 2% over all blocks, or length over stroke width under 3.** ALIVE needs also 2% or more in at least half of the blocks.
- Comparison: the same after moving the ink 1 mm in six random directions (what chance gives). Errors by drawing blocks again.

### E. The next sheet as a second witness
- Which side of the slab is the outer one: darker just outside than just inside, one sign per block; a block where the two sides differ by under 2 grey levels is left out.
- From points on the outer face, rays outward to 504 um: gap (scan falls under and rises again over the block's papyrus threshold), next sheet's back, next slab, its outer face.
  T = distance from the next sheet's back to its own written face. T does not depend on how high the ink stands on the first sheet; the gap itself does, so the gap is only reported.
- INK points: ink within 30 um of the face. BARE: same piece of sheet, 0.15 to 1 mm from ink. Cells of 1 mm on each sheet piece; ink minus bare inside each cell; error from the spread
  between cells of all blocks. p from 100 false maps: the ink pattern moved (and turned over) within the same piece of sheet by 0.5 mm or more.
- **Dent** = |change of T| 0.5 um or more, 4 errors or more, p 0.01 or less. **Copy** = ink on the next sheet's back (gap 30 um or more, so that no blur leaks over) 1% or more of the ink on
  the own face, 4 errors or more, p 0.01 or less. Scan brightness there is reported.
- **KILL E: neither, while the errors are small enough to have seen them (3 errors under 0.5 um and under 1%).** Larger errors: "not decided".
- Control: thickness of the slab BEHIND the written sheet. If it moves too (4 errors, p 0.01), a dent is void: letters then sit where sheets differ anyway.

## Meaning
| Outcome | Meaning |
| :-- | :-- |
| C0 STOP | my use of the tool or its calibration is wrong; nothing is claimed |
| C2 under 1.15 and noise under 10% at 25 to 40 um | noise is not what hides ink at 9 um: denoising and raw-data work do not pay; better labels and finer scans do |
| C2 1.15 or more, or noise above 30% | denoising or more exposure can help; the size of the gain is stated |
| a filter gives 1.3 | try that filter in training; confirm on another scroll first |
| D alive | ink that surface-based networks cannot see; look at what it is before saying more |
| E dent | a channel that needs no ink contrast; next step: does it survive at 9 um? |
| E copy only | may be the network's habit; needs the 137 keV scan before it counts |
| all dead | three doors closed, with limits stated |

## Public output
Numbers, tables, average profiles. No picture or crop of Scroll 1, no block position, no list of parts, no transcription.
