# Unusual-transits pilot (stretch goal)

**Question (Nick, Dec 16):** are there planets that don't behave like the ones in our solar system, and does a
search built for neat, evenly spaced transits miss them? Before any full run we tested cheap searches on systems
already known to be odd, to see whether they find them, and on control stars, to see how often they find
something that isn't there. **Nothing here is a new planet or a claim of one.**

Code: `tools/analysis/odd_transits.py` (search pieces) and `tools/analysis/odd_pilot.py` (the pilot runs).
Star lists and the published transit times used as answers are in `data/odd_pilot/`. All runs used Kepler
long-cadence PDCSAP light curves from MAST's public S3 bucket, on one 4-core machine (free).

## Three kinds of odd transit

| Kind | Known examples tested | Search | Found the known cases? | False alarms on controls | Full-run cost |
|---|---|---|---|---|---|
| **Timing wobbles** (a second planet tugs the transits early and late) | Kepler-9, KOI-142, Kepler-30, KOI-1474 and 7 other wobblers | QATS (a search that lets each gap between transits vary) and a wobble-tolerant fold (each transit may slide by up to one transit length) | Strong wobblers: yes, QATS gives much more signal than a strict fold (KOI-142 MES 55 → 233, Kepler-30 b 23 → 159, Kepler-9 b 158 → 294; the tolerant fold gives KOI-142 218). Planted planets: at MES 14–20 with wobbles of 1–2 transit lengths, the tolerant fold found 40 of 60 and the plain fold 27 of 60; at MES 8–10 the plain fold is better and wobbling ones are mostly missed | Wide QATS on quiet stars: max z 12.2 (a spotted star at 16 d); 0 of 131 controls above z 12.5. Planted-test thresholds set on 117 blank runs | Python: ~4 CPU-minutes per star per pass, ~14,000 CPU-hours for 200,000 stars, too much. As a pre-step in front of the existing GPU fold it would cost about one more main-search pass (tens of dollars up to ~$170); needs a GPU test |
| **Two-star (circumbinary) planets** (transits whose times and depths change from one crossing to the next) | Kepler-38, -47, -64, -413, -453, -1647, -1661 (published transit times); Kepler-16, -34, -35 (no time tables found) | Remove the binary's eclipses, then list the deepest single dips | 5 of 8 systems with data have a real crossing among the first 10 of their 15 listed dips (deepest first) (Kepler-453 top dip SES 46, Kepler-1661 3 of 3, Kepler-64 4 of 16, Kepler-38 2 of 5, Kepler-413 3 of 8); Kepler-47's transits are too shallow (0 of 32); Kepler-1647's fall in eclipse gaps | 40 ordinary eclipsing binaries: 12 have a leftover dip at SES ≥10 and 4 at ≥20 (flipped: 6 and 0). Leftover eclipses swamp a single-dip list; an orbit-consistency step is needed before this is a search | ~2,900 Kepler eclipsing binaries at a few seconds each: free |
| **Lopsided or changing dips** (comet tails, dust from a disintegrating planet) | KIC 3542116 and KIC 11084727 (exocomets), KIC 12557548 and KOI-2700 (disintegrating) | Comet-shaped template (sharp start, slow tail) against its mirror image; depth scatter and post-transit dimming for the dust planets | All 6 published comet dips of KIC 3542116 are in its top 7 (SES 27, 21, 15, 9, 6, 6); KIC 11084727's top dip falls in its published window. Post-transit dimming: KIC 12557548 6.0σ, KOI-2700 2.5σ, ordinary planets ≤1.8σ | 60 quiet stars: lopsided dips with SES ≥15 in 3 (flipped: 1), ≥20 in 1 (flipped: 1). Depth scatter alone also flags multi-planet and wobbling systems, so only the post-transit dimming is specific | ~1 CPU-second per star, ~60–100 CPU-hours for 200,000 stars: free on GitHub runners or Oracle/Vultr credits |

## Details

### Timing wobbles

- **QATS on known wobblers** (period range 2–300 d, gaps allowed to vary by ±1.5 %): every strong known wobbler
  came out far above a strict periodic fold. In multi-planet systems the strongest planet hides the weaker ones
  (Kepler-9 c is found, but KOI-277.02 and KOI-137 siblings are not), so a full search would need to mask each
  find and search again. KOI-1474 was found at half its period.
- **First planted test (400 planets, MES 7–16):** wide QATS found none. With per-transit signal this low,
  letting every gap move adds more noise than it gains. QATS only pays off when single transits are already
  visible.
- **Second planted test (360 runs: 240 planted, 120 blank, half of the blank ones flipped)** on 60 quiet stars,
  periods 6–90 d, transit lengths 2.5 or 5 h, wobble amplitude 0, 1, 2 or 4 transit lengths. Each method's
  threshold is the second-highest z in the blank runs (about 1 % false alarms); one control star with a real
  6-day stellar signal (KIC 8739797) was dropped from the blanks and plants.

  | Found at MES 14–20 | no wobble | 1 length | 2 lengths | 4 lengths |
  |---|---|---|---|---|
  | Plain fold | 26/28 | 19/31 | 8/29 | 6/31 |
  | Tolerant fold (±1 length) | 24/28 | 25/31 | 15/29 | 9/31 |
  | Tolerant fold (±3 lengths) | 15/28 | 17/31 | 14/29 | 10/31 |
  | Narrow QATS | 23/28 | 21/31 | 19/29 | 12/31 |

  At MES 8–10 the plain fold found 19 of 33 non-wobbling plants and every method found at most 6 of ~30
  wobbling ones. Wobbles of 4 transit lengths are mostly missed by everything.
- **Caveat:** these thresholds come from a narrow period window around each plant. A search over all periods
  makes many more tries and needs a higher threshold, so a full-period blank test comes before any full run.
- **Known limit of the QATS code:** it picks the transit sequence with the largest summed signal and only then
  divides by the square root of the number of transits. Carter & Agol's version weighs that count inside the
  search, so ours leans toward sequences with more, weaker transits. It did not stop the known wobblers being
  found, but a full run should use the proper objective.
- The background-stars work (PR #12) is building a wobble-aware *vetter* test; this pilot is only the
  *search* side.

### Two-star planets

Eclipses are cut out by folding at the binary's period; the cut is decided on the unflipped light curve so the
flipped control loses the same stretches. Dips within half a day of a data gap are skipped (edges gave large
false dips). The QATS period search on these stars gave z of only 2–5 for the known planets, because the
crossing times change too much, so a list of single dips is the useful output. The next step would be checking
whether two or more dips fit one orbit around the binary.

### Lopsided and changing dips

The comet template finds known exocomet dips well. On quiet controls its false alarms are rare but not zero; a
spotted star (KIC 7699517) gives a large symmetric dip that the mirror test rejects. For disintegrating planets,
dimming that continues after the transit (dust trailing the planet) separates the two known cases from ordinary
planets; depth scatter from transit to transit does not, because timing wobbles and multi-planet blending also
cause it.

Only comet tails of 0.1 and 0.25 days are searched. Longer tails (0.5 and 1 day) were silently skipped in the
first version because of a bug the review found; once fixed, they picked up starspot wobbles (22 of 60 quiet
stars gave a lopsided dip at SES ≥15), so they were left out. The known exocomet dips are all found with the
short tails.

## Wobble search: full-period false-alarm test (Dec 17)

The planted test above set thresholds in a narrow window around each plant. This test ran both folds (plain and
tolerant ±1 length) over every period from 1 to 300 days on the 340 quiet stars of the glow pilot, real and
flipped, on free GitHub runners (`odd_fap.py`, `odd-fap.yml`; results and `table.txt` in `data/odd_full/fap02/`).
28 of the 340 have a known transit, TCE or eclipsing binary and were dropped, leaving 624 blank runs. The z score
is the same statistic the planted test used, so the new thresholds apply to it directly.

Over all periods the blanks reach much higher z than in the narrow window, mostly from starspot and pulsation
periods near 1–3 days that both folds pick up. Setting each method's threshold so 1 % of blank runs cross it,
and (since a transit only dims) not counting a blank peak that the same star's flipped curve also shows:

| Found at MES 14–20 (1 % false alarms) | no wobble | 1 length | 2 lengths | 4 lengths |
|---|---|---|---|---|
| Plain fold (z ≥ 13.8) | 24/28 | 15/31 | 6/29 | 6/31 |
| Tolerant fold (z ≥ 9.3) | 12/28 | 16/31 | 8/29 | 7/31 |

At MES 8–10 the plain fold finds 9 of 33 non-wobbling plants and the tolerant fold none. Without the flip veto
the thresholds are higher still (plain 31.7, tolerant 11.4) and both lose most plants. At 5 % false alarms the plain
fold is ahead or level on wobbling plants too (plain 21/10/7, tolerant 17/10/7 at 1/2/4 lengths). The flip veto
was applied to the blanks only; the plants' flipped curves carry no planted signal, so it would rarely touch them.

So once both folds face the same all-period test, **the tolerant fold shows no clear overall gain over the plain fold**: it gains
one or two wobbling plants and loses half the steady ones. The edge in the planted test came from its narrow
window. A GPU version of the tolerant fold is not worth building. QATS still pays off on strong known wobblers
(KOI-142), but only where single transits are already visible, which the main search finds anyway.

## Full comet run (Dec 17)

The lopsided-dip search ran over the whole Kepler star list (199,995 of 200,038 stars; 39 had no files, 4
failed) on free GitHub runners, real and flipped light curves alike (`odd-hosted.yml`, results in
`data/odd_full/comet01/`).

**Spacecraft effects first.** A dip seen by many stars at the same time is the spacecraft, not a comet. Times
where far more light curves than usual (more than 3 × median + 3, in half-day bins, real and flipped pooled, each
light curve counted once per bin) have a lopsided dip of SES ≥ 10 were cut: 180 bins, about 6% of the mission. This also cuts one of the six known
KIC 3542116 comet dips (day 1175.6), so a few real dips are lost this way.

**Faint dips are noise.** Stars with no known transit or eclipse that have a lopsided dip, real vs flipped:

| SES at least | 10 | 15 | 20 | 30 | 40 |
|---|---|---|---|---|---|
| Real | 7,568 | 2,104 | 780 | 254 | 151 |
| Flipped | 7,863 | 2,337 | 972 | 289 | 98 |

Below SES ~40 the flipped curves give as many lopsided dips as the real ones (flipped flares and starspots), so
a faint lopsided dip on its own means nothing. (Counts are among the 5 strongest dips kept per light curve; a
lopsided dip weaker than a star's 5 strongest dips of any shape was not kept.) Using the same cuts on both (no known signal, at most 3 such dips
per star, nothing comparable in the other flip), the real curves have more only at the top: SES 50 and up, 69 stars vs 27;
SES 100 and up, 25 vs 2 (`shortlist_ses20.csv`).

**What the strongest dips are.** The 90 dips with SES ≥ 50 on those 69 stars were drawn and sorted by eye
(`vet50/`, `tools/analysis/odd_comet_vet.py`):

- 41 are in the first weeks of the mission (days 120–155), when the camera was still settling.
- 14 are pixel sensitivity dropouts (an instant drop and a slow recovery, which looks exactly like a comet tail).
- 20 are variable or very noisy stars, and 5 are very short dips at data gaps.
- 1 is **Boyajian's Star** (KIC 8462852), its famous 15% dip at day 792, found with no prior knowledge.
- 2 are two matching 3% dips on KIC 8508736: probably an eclipsing pair with a long period (the star is in
  Kawahara & Masuda's 2019 list).
- 7 are clean single deep dips. 5 of them (KIC 7947784, 6234593, 10190048, 8426957, 5623581) are already in
  published long-period single-transit lists (Herman et al. 2019, Kawahara & Masuda 2019,
  Foreman-Mackey et al. 2016; `data/known/known_longperiod_kics.csv`). Two are not in those lists:
  KIC 5125633 (8.4% deep, ~4.9 h at half depth, day 670.3) and KIC 9413755 (0.93% deep, ~6.9 h at half depth, day 1475.6). From the catalogue
  star sizes, if each dip is the object crossing that star, the object is nominally about 1.9 and 1.7 Jupiter radii
  (central crossing of a uniform, undiluted disk; limb darkening, impact parameter, dilution and the KIC radius
  error are not included, so these are rough): a small star or an inflated giant planet. A single dip cannot rule
  out a grazing eclipse or a glitch. **Where the light comes from is not established:** an earlier note said the
  light centre does not move during either dip, but that check was never committed and cannot be reproduced, so
  both dips are "centroid inconclusive" until a committed centroid test (with its uncertainty) is run.
  (Correction 2026-12-17, after the MAI-2 review: the 9413755 duration was 12 h, which was the full event window,
  not the 6.9 h half-depth width.) One dip each; nothing more can be said from Kepler alone.

So the full run found no new comet. It does show the search works at scale: it independently recovered the
best-known odd dip in Kepler and five published single transits, and the false-alarm rate is now measured.

## What a full run would need

1. ~~A full-period blank test for the wobble-tolerant fold~~: done Dec 17 (above); the tolerant fold does not
   beat the plain fold, so:
2. ~~A GPU version of the tolerant fold~~: not worth building.
3. For two-star planets, an orbit-consistency check on the single-dip lists.
4. ~~The lopsided-dip search over all stars~~: done Dec 17 (above).

## Review (Dec 16)

A second model (DeepSeek via OpenRouter; the run fell back to Tencent's hy4-flash) reviewed the code and this
write-up. Two code bugs were fixed: long comet templates got no noise estimate and were silently skipped, and
the flipped controls did not remove flares the way the real curves remove outliers (a flare turns into a dip
when flipped). The planted-planet test was rerun with the fix; only the ±3-length tolerant fold's row moved (its threshold fell). With the fix the flipped controls changed a little (wobble search on flipped quiet stars: max z
10.4 → 7.8; flipped eclipsing-binary leftovers at SES ≥20: 2 → 0 of 40) and the comet results did not change.
Three labels in this write-up were also corrected (QATS vs tolerant fold, transit lengths, the two-star dip
count).

A second DeepSeek review (Dec 17, about 3 cents) covered the full comet run and the false-alarm test. Fixed: the
shared-time cut counted dips instead of light curves, the secondary-eclipse match was applied to planet signals,
the known-signal window was too wide, and the write-up's star count added overlapping bands (69 stars, not 73).
None of these changed the bad times or the shortlist. Also noted here: only the 5 strongest dips per light curve
were kept, and the false-alarm rate is per light curve (real and flipped each count).

## Sources for the answer key

Published transit times from arXiv 1208.3712 (Kepler-38), 1904.07255 (Kepler-47), 1210.3612 and 1210.3850
(Kepler-64), 1401.7275 (Kepler-413), 1409.1605 (Kepler-453), 1512.00189 (Kepler-1647), 2001.02840 (Kepler-1661)
and 1708.06069 (KIC 3542116; the KIC 11084727 dip window is read from a figure in the same paper). The
Kepler-1661 times are model predictions from its paper.


## Review notes (MAI-2, 2026-12-17)
- The 69 vs 27 stars above SES 50 (25 vs 2 above SES 100) reproduce from the committed event file, and real and
  flipped curves get the same preprocessing. The counts are conditional on keeping the top five events per star;
  a population-wide false-alarm rate would need every qualifying event kept.
- Wobble test: at 1 % FAP the tolerant fold is slightly better on every wobbling bin (16/31 vs 15/31, 8/29 vs 6/29,
  7/31 vs 6/31) and much worse on steady planets (12/28 vs 24/28); at 5 % it is tied or behind. Limits: the
  flipped-curve veto lowers the noise threshold but is not applied to the planted planets, and plants are scored
  near the planted period rather than recovered from the full spectrum. The direction stays dropped (no GPU
  version), but "no better" is too strong; the result is mixed.
- KIC 5125633 and 9413755: centroid not established (see above).
