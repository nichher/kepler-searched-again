# RULES_SHEET: does a published spiral fit stay on one papyrus sheet? Frozen 26 Dec 2026 (UTC), before the run
**Question.** A spiral fit has no visible breaks. Does its surface stay on ONE sheet for 107 mm, or does it slide over to the neighbouring sheet?

## Words
- **107 mm stretch:** 107 mm measured ALONG THE WINDING (around the roll), on the fitted surface, at one height. Windings are joined end to end. Lines are drawn every 0.6 mm of height.
- **Switch:** the surface moves more than 0.6 of the local sheet spacing away from the sheet it was on, for at least 1 mm. Marks nearer than 5 mm on one line are one switch.
- **Visible:** at least one judge follows a sheet nearer than half a spacing to the surface.
- **What it cannot tell.** The bands are 7.5 to 14 mm high. Lines along the height give a rate per mm over that height only. That 35 mm or 107 mm of height would hold is an extrapolation and never part of the verdict. The line search needs 107 mm of HEIGHT and 38 mm along the winding (`fold.py`), so a PASS here is necessary, not sufficient.

## Data (public)
- Main: fits by J. and A. Gilman, PHerc. 1545, 1218, 1203 (1,500 slices, windings 10 to 129, unsnapped `fitted` meshes). Extra, not in the verdict: their 0846B (scan judge only), C. Rodrigues' 0191 and 0826 (800 slices).
- Human controls: PHerc. 1447 w058, w060, w062 (Y. Nader: spiral fit, then edited by hand in VC3D; 71 to 77 mm long, 30 mm high); PHerc. 0139 w041 to w048 (team segments, about 75 mm long, 50 mm high, scan judge only).

## Judges
1. **Scan (CT), level 0.** Straightened along each line. Only free-standing sheets are followed (air on both sides, thickness 2.5 voxels to 1.6 times the median). In pressed places it is silent.
2. **HerculeX (HX) m7 pieces** crossing the surface normal within 40 voxels; the piece under the surface is followed. If only that piece moves and its neighbours do not, HerculeX jumped, not the fit.
Both: hand-over to another piece only at the same offset (0.3 spacing) within 0.5 mm. Across a silence up to 3 mm the offset is carried over as a phase. After a longer silence the count starts anew.

**Circularity.** The fits' tracks and the HX pieces both come from the same m7 surface prediction, so they can be wrong together. The scan judge does not use m7. Rates are printed for each judge alone.

## Numbers
Rate L = switches per 100 mm of visible line (length on the surface; lines along the height wander, so they are longer than the band is high), both judges together; 95 % range by redrawing blocks of 30 mm along the winding. Share on one sheet = exp(-1.07 L). It assumes switches are independent and that silent (pressed) places are no better than visible ones; they are probably worse.

## Controls. If one fails: NO VERDICT
- **C1 human meshes must pass:** each at most 0.5 switches per 100 mm, visible at least 20 %.
- **C2 moved over by one winding must fail:** within each 60 mm the surface is moved to the neighbouring sheet within 3, 10 or 30 mm. At least 80 % of the 10 mm moves found (at least 20 tested), in every main scroll and both human sets. A CONSTANT shift by one winding lies on the next sheet everywhere, so a continuity test must pass it; the self-test shows that.
- **C3 half-spacing shift:** on the human meshes the share of nodes within a quarter spacing of a sheet must fall by at least 20 points.

## Verdict (1545, 1218, 1203)
- **KILL:** in at least 2 of 3, under 10 % of 107 mm stretches stay on one sheet even at the lower end of L minus the worse human rate.
- **PASS:** in at least 2 of 3, at least 10 % even at the upper end of L divided by the lowest share of planted moves found, and visible at least 40 %.
- **Otherwise CANNOT TELL**, which counts as not passed. Two or more main scrolls missing: no verdict.
A PASS does not start the paid fit. That is Nick's own decision.

## Seen before freezing
Used to build the scan judge: 14 mm of one line of the PHerc. 1545 fit (w069/w070; half of it pressed, no switch found; HX drawn on it too) and about 56 mm of PHerc. 0139 w044/w045 (no switch; visible 33 to 61 %). No rate of any scroll. The thresholds come from these pictures and from invented data. The authors' own remarks (0191: winding density unresolved; 0826: overlapping fits disagree) were known.

## Public output
Counts, rates and percentages. No positions, pictures, ink or text. No change after freezing except crashes, listed in DEVIATIONS.md before results are read.
