# Changes after freezing RULES_CDE.md (all 25 Dec 2026, before any real number of C, D or E was made)

Seen when these were written: the result of test A, told to me by the coordinator. On PHerc0500P2 the averaged ink-minus-bare profile is not visible in any scan: 2.215 um strongest
|t| 1.7, p 0.86; 9.362 um |t| 1.9, p 0.72; shape and brightness models score about 0.52 (0.50 is guessing). Of my own tests only: self-tests on made-up data; rehearsals of C on the
published volume with invented strokes and noise (its agreement with the 2.215 um scan was shown there, mixed with the invented noise: about half the signal at 30 um); a plumbing run of D/E on one 0.9 mm crop of Scroll 1 of which I read only counts (points, rays that worked, cells), no result.

1. **C2 (ink with half the angles) is reported as NOT USABLE.** Its own rule says so: it counts only if the published volume shows the ink effect. A ratio of two zeros means nothing. This is no
   "kill" and no "pass". The same holds for the four filters' gain on ink.
2. **C1 (the two halves of the angles) is now the main result of C**, with the limits already frozen (noise share at 25 to 40 um above 30%, under 10%, between). Added, none of them deciding:
   - correlation of the halves for the whole slab beside the papyrus body only;
   - two more slabs of 128 slices, at 15% and 85% of the labelled heights, same checks; the first slab decides, the others show the spread;
   - noise share for the other filters. A round filter scales signal and noise of one detail size alike, so the share per size cannot change, only the mix over all sizes. Computed from the
     per-size numbers, and checked once with a real rebuild of both halves at delta_beta 100;
   - what twice or four times the angles (or dose) would give: with noise share n, signal s = 1 - n, the signal share becomes 2s/(2s+n). This holds if noise falls as one over the number of
     pictures. Test of that: two quarter sets (0/4, 2/4). Their noise power must be 2.0 times that of the halves; more means streaks from too few angles, which more dose per picture
     would not remove but more angles would.
3. The thin shell runs last and only for the four 256-slice parts with most labels: it still gives the noise share of flattened papyrus after averaging 1 to 15 pixels. Test A's held-out
   scores per version are dropped (they were about 0.52 on the published volume).
4. D and E keep their frozen rules. They take WHERE the ink is from the network's ink volume, so they inherit its errors. Test A is one more reason for care: labels of that kind need
   not mark anything that averages to a visible change of the scan (it was another scroll and other labels).
5. Found in rehearsal, code only: the sub-voxel shift finder was biased by up to 0.3 voxel on layered papyrus (three-point parabola); replaced by a least-squares step (error now under
   0.01 voxel on known shifts). A wide search for the whole-voxel place of the rebuilt grid was added.

---
# Part 2: changes before the second run (ct2), 25 Dec 2026

**Seen when these were written:** all of the first run (51848946818). C: no result; the first slab was rebuilt once, 15 to 16 slices off the published numbering, whole-voxel match 0.84 to
0.89; nothing about noise was seen. D: verdict DEAD on 7 finished blocks (off face 1.58%, range 0.56 to 2.63, limit 2%). E, 5 usable blocks of 8: ink on the next sheet's back 0.196 +- 0.016 of
the own ink, p 0.0099; change of T -2.1 +- 1.9 um; and the average ink profile along the ray. That profile falls smoothly from the own face (140 grey levels at 0, 61 at 38 um, 27 at 58 um,
18 at 77 um, 12 at 125 um, 4 at 200 um) and shows **no bump of its own at the next sheet's back**, which lies at 40 um in the median. Inside the own sheet it falls the same way (44 at -48 um,
40 at +48 um). None of the numbers defined below was seen.
**My expectation, said beforehand:** the 20% is the tail of the own ink (the network's blur), plus shared text lines further out. Not a copy.

6. **Why the frozen "copy" number is not enough.** It compares ink with bare points and the false maps moved the pattern in any direction. So it is large for blur through a 40 um gap, and also
   for text lines that lie at the same scroll height on neighbouring sheets. It stays in the table as `second_bump_share_frozen`, but **no longer decides**.
7. **New numbers.** All are shares of the own ink (ink minus bare, on the same rays), in the window -5 to +20 um around the next sheet's back. Gap classes 30-50, 50-70, 70-100, 100-150 um; under
   30 um blur and contact cannot be told apart and nothing is claimed. Errors: whole blocks drawn again, 500 times.
   - `over_air`: share at the next back, minus the share at the SAME distance in free air, on rays whose gap is at least 45 um longer. Blur is the same in both, a copy is only in the first.
   - `over_behind`: share at the next back, minus the share as far BEHIND the own face (gaps under 70 um only; further back lies the previous sheet's writing). A copy is only in front.
   - Two kinds of false maps, 100 each, 0.4 mm or more, wrapping, half of them turned over: moved ALONG the winding only (text lines stay on themselves) and in HEIGHT only.
   - Correlation map between own ink and ink on the next back, shifts to 1.2 mm both ways: place of the peak, width at half height above the shelf, height of the shelf along the line and across.
     The same for own ink with itself (width of a stroke) and with the next WRITTEN face (shared lines, for comparison).
8. **Mirror or not:** seen from its own sheet a print is mirrored, but here both sheets are measured in one common frame. There a print lies exactly on its source, not turned over, at shift
   zero. Turning the pattern over along the winding must destroy a print and leaves shared lines alive; that is why half the false maps are turned over.
9. **Verdict on a copy** (at least 8 usable blocks):
   - **TRANSFER** needs all of: `over_air` and `over_behind` each 1% or more and 4 errors or more; `over_air` survives moves along the winding (p 0.01 or less, and the moved maps give less than half of
     it); peak within 50 um of zero shift; width in both directions at most 1.5 times that of the own strokes.
   - **LINES**: both excesses are there, but moving along the winding leaves half or more of it, or p is above 0.01.
   - **BLUR**: the raw share is there, and neither excess is. If the errors are too large to exclude a 1% copy, that is said beside it.
   - **NOT EXPLAINED**: an excess that is broad or out of place. **NOT DECIDED**: anything else.
   - Gap width: print needs contact, blur also falls with the gap, so this cannot separate the two. Shown per class, not deciding.
10. **Dent:** frozen limits stay, and all three kinds of false maps must give p 0.01 or less. The first run's error (1.9 um with 5 blocks) shows that 0.5 um cannot be reached; expect "not
    decided" with the smallest dent that would have been seen.
11. **Blocks:** the list goes on by the same frozen order to 24 blocks (8 per third of the height); the first 12 are the same as before. D keeps the frozen 12 blocks and its frozen
    verdict; the finished 8 results are reused. E uses all usable blocks of 24. Its rays are measured again for the first 8 (their sums per cell were not saved) and the old numbers must come out the same.
12. **Even TRANSFER would be a statement about the network's ink**, not yet about ink: the network has seen the scan around the point and may paint through. It would need a second scan.
13. C: same rules. The program ran on 1 of 16 cores (a setting of my helper file reached it); now it gets all, a test guards it, and the measured geometry is saved with the results. The
    known shift of 15 slices is used as the start and checked again by the wide search.
