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
