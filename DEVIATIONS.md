# Changes after freezing RULES.md (all made 25 Dec 2026 BEFORE any real result was seen)
Seen at that point: self-tests on made-up data only, plus a plumbing run of A on a crop of PHerc0814 of which I read only the alignment (0.26 pixel
spread, tile match 0.94) and that it finished; its results were deleted unread.

1. Test A, tree check: 60 rounds, 15 leaves, at most 10,000 training pixels per fold (default settings took too long). Secondary look only.
2. Test B, letter score L is unfair: on a made-up alphabet with NO one-handed letters it still gave 0.18, because the group is chosen to fit the letter.
   It stays in the tables. New score L2 = best fit of a letter over ALL groups minus best fit of its mirror image over all groups. This is the "handedness score" of
   ALIEN.md done fairly. Reported, not decisive (sigma_H decides, as frozen).
3. Test B, RECOGNISED let through false N and round S on that same alphabet (they look like H and O). I report the frozen count and a STRICT count, where one-handed letters
   also need L2 of 0.10 or more. A pass needs the frozen rule AND the strict count at 5 or more, so this only makes passing harder.
4. Test B, null for the letter fit: with 3 SCR and 2 GAP draws a 95% point does not exist; the largest of the five is used.
5. Test B, second method SOFT: every window is shared among groups and shifts by probability (maximum likelihood, the usual choice in cryo-microscopy at low signal). Reason:
   a template of one letter has about 6.8 x s sigma, and the hard method searches 6,840 template positions, where noise alone reaches about 4 sigma. So the hard
   method should die between s = 1 and 0.5, for a reason that is the method's and not the data's. On made-up pages the hard method did fail at 0.5 (4,000 windows).
   SOFT runs at s = 1, 0.5, 0.3 only. The frozen kill is judged on the hard method; if hard fails and SOFT passes the same numbers, I say so as a second look, not as a pass.
   PREDICTION: hard passes clean and 2, is marginal at 1, fails at 0.5 and 0.3; ROWS stays far above 5 sigma at every s (so KILL B2 is likely).
6. R (agreement of halves) is high even for scrambled pictures (0.84 on made-up pages), so it says little alone.
