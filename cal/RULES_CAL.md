# RULES_CAL, frozen 26 Dec 2026 (UTC). No ink value of the volumes below has been read by us.
Question (Nick): is the line test proven on a known, unbroken, about 4 inch tall sheet at about 9 um, in a scroll the ink model never trained on?
## What exists
- PHerc0841 (9.366 um; sheets by GreenTomato5, z 8500 to 15000): 76 mm tall at most, so NO 107 mm unit. Units 75 x 38 mm with >= 3 hand letters: about 59.
  In neither training list of ink96 or argus-v3. The argus-v3 volume's SETTINGS were chosen on this scroll's labels.
- PHerc1451 (8.64 um; same author): 153 mm tall. 107 x 35 mm units with >= 3 hand letters: about 2; with >= 1: about 5. TOO FEW for a decision; ink96 only. Report only.
- Unbroken: checked on 8 windings, 57 to 100 % of a unit is one piece (HerculeX sheets: 1 unit of 108 reaches 50 %).
So 0841 at 75 mm decides, and the step from 75 to 107 mm is taken from Scroll 1 (tuning maps, calib1/height_s1.py): found at 107 / found at 75 mm =
1.15 (clean ink), 1.5 (AUC 0.94), 2.0 (AUC 0.80). The largest, 2.0, is used, in favour of the method.
## Measured
Level = 99.9 % of own row scrambles, text and control units pooled. Ink: argus-v3 volume; ink96 last and 14000. Variant S0 (value at the sheet) decides, S1 (3x3 maximum) is
reported, so nothing is tuned. Mask: mesh AND CT > 0. The same lettered areas are cut into 50 and 35 mm units. argus-v3 is also spoiled with noise (1, 2, 3 spreads).
## Marks, for each ink volume by itself (75 mm units with >= 3 hand letters; at least 20 usable units, otherwise TOO FEW UNITS)
- PROVEN at 9 um: found >= 50 % and along-line control <= 2 %.  - USABLE: 20 to 50 %.  - CLOSED for good: found < 10 % (so < 20 % at 107 mm even with the factor 2.0).
- 10 to 20 %: UNDECIDED at 107 mm.  - Control above 2 %: CONTROL FAILS, no other verdict.
ink96 decides about whole prize scrolls (only it covers them); argus-v3 decides about the method when the ink is good.
## Checks before any score counts
Letter boxes must be brighter than the ring around them in >= 65 % of letters (argus-v3), else the geometry is wrong and nothing is reported. Decoder check as in RULES_WHOLE.
Truth that is not our statistic: hand letters must sit on the found lines (phase test, p reported).
## Expected, written down before the run
argus-v3 (AUC 0.88 on this scroll): 10 to 35 %. ink96 (AUC 0.64 to 0.67): 0 to 5 %, so CLOSED for ink96.
## Bias
Hand letters were marked on ink maps where letters could be seen, so the find rate is that of READABLE places: PROVEN would be optimistic, CLOSED is safe.
No pictures, no transcription. PHerc0841 and PHerc1451 are not prize scrolls. Credit: Vesuvius Challenge open data, GreenTomato5, yupengtang (CC BY-NC 4.0); forrest (ink96); ruiconte (argus-v3, MIT).
