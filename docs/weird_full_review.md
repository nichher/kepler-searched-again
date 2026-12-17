# Weirdness search, full run: review (Dec 17)

The anomaly score was run on all ~200k Kepler long-cadence targets. Nothing in the top of the list is a new kind of
object: the top is dominated by instrument problems and known eclipsing binaries. Among the stars the labels leave
"unexplained", the ones that stand out are big slow variables (mostly red giants with few quarters of data), flares,
and a handful of events that turn out to be shared with other stars on the same day. One star, KIC 9071514, shows
repeated outbursts that look like a dwarf nova and is worth a catalogue check.

Run 49955650749 (branch `claude/project-thread-mmc472`, code at 6fa17bf4). 200,038 stars listed: 196,982 had
features, 3,012 too little clean data, 39 no files, 5 errors. The run only computed features; scoring
(`weird_score.py`) was done here, locally, on the merged features.

## What fills the top

| Rank range | Instrument / glitch labels | Known KOI or TCE (incl. EBs) | Periodic variable | Unexplained |
|---|---|---|---|---|
| 1-100 | 79 | 18 | 0 | 2 (+1 answer key) |
| 1-300 | 195 | 96 | 4 | 4 |
| 1-1000 | 549 | 397 | 28 | 23 |
| 1-3000 | 1,716 | 1,026 | 135 | 117 |

Of the top 3,000, 1,018 are in the Kirk et al. 2016 Kepler EB catalogue. The answer-key oddballs rank lower than in
the 10k pilot: Boyajian's star is 71st of 196,982 (top 0.04%), the best heartbeat stars 692-1,249, the disintegrating
planet KIC 12557548 18,958th, the self-lensing binaries 23,000 and below.

## Problems found in the scoring at full scale

1. **The shared-day glitch test misses rare large spacecraft events.** At 200k stars the background is about 88 stars
   with an event in every half-day bin, almost all weak. A moment when a few stars jump by thousands of noise units
   at once is not significant against that. Example: at BKJD 1104.6, nine stars brighten by 50 to 9,000 noise
   units within 0.3 d (8379898 by 20x, 10618875, 3219237, 11408304, 7199037, 5612543...); two of them sit in the
   "unexplained" top 600. Same at BKJD 996.3 (3346436 and 6307062, both ~1,500-noise-unit dips), 1446.1 and 1469.6.
   The test itself is not miscalibrated: 75% of all strongest events sit in half-day bins with a median 15 times the
   local background, so the spacecraft dominates the event list. A first strength-weighted test
   (`tools/analysis/weird_strong_coinc.py`) is not good enough yet: with EB eclipses in the pool it flags hundreds
   of known EBs, without them its local rate is still too high to flag the 1104.6 cluster. The better fix is a
   time mask built from this run (dates where many stars have strong events), applied before the features are
   computed: the same "shared-glitch mask" already on the task list.
2. **Short data sets rank high.** 45% of the top-300 unexplained stars have fewer than about six quarters of clean
   data, against 12% of all stars; the top 100 have a median of four quarters. The smoothness and
   "variance not explained by one period" features reward a big slow variable caught for a short time, which is
   mostly red giants observed only in Q0-Q5.
3. **Extreme scores saturate.** Normal scores are clipped at probability 1e-4, so at 197k stars the ~20 most extreme
   stars in every feature all get +3.7 and tie (291 of the top 1,000 have a +3.7 driver). The clip should scale with
   the sample (about 1/(2N)).
4. `per_frac` (share of variance one period explains) can be slightly negative, and a star with no period gets
   0.082 d (the grid's lower edge) as its period: harmless for the score, confusing in the table.

## Unexplained stars at the top, looked at by eye

The 45 highest-ranked "unexplained" stars were plotted (whole light curve, strongest event, fold, raw SAP flux).

| Rank | KIC | What it shows | Call |
|---|---|---|---|
| 21 | 10841730 | Dips of up to 50% lasting about 6 days, a few times, irregular; raw SAP flux jumps where PDC has gaps | Instrumental. A known wide binary of two pulsating red giants, P 2,917 d ([arXiv 2601.12773](https://arxiv.org/abs/2601.12773)); a giant this bright is saturated, and the dips look like flux leaving the aperture, not eclipses |
| 1255 | 9071514 | Outbursts of 2x to 10x lasting 5-10 days, about every 30 days; data only Q14-Q17 | Probably a dwarf nova (cataclysmic variable). Added late to the target list, which suggests a known object: needs a VSX/SIMBAD check |
| 453, 555 | 8379898, 10618875 | One brightening of 20x and 2.5x for a few hours | Instrumental: the BKJD 1104.6 event seen in nine stars |
| 625 | 3346436 | One symmetric 15% dip lasting a day | Instrumental: 6307062 dips the same day |
| 1055, 1198 | 11824498, 4473355 | Single bright spikes | Instrumental: shared with 2-6 other stars (1446.1, 1469.6) |
| 1299 | 10454901 | Smooth 2 ppt wiggles lasting weeks in Q4, Q8 and Q16 only | Instrumental: same season every time (light from a neighbour in that orientation) |
| 940, 1486 | 7033670, 8454245 | Noise jumps in the last quarters | Instrumental |
| 1228, 1275, 1295, 1415, 1443, 927, 882, 1188 | 2441154, 3219046, 7505473, 10553513, 9593432, 9396972, 11755098, 10452840 | Flares (one at 36x, 7505473) on spotted stars | Real, ordinary flare stars |
| 64, 259, 286, 308, 392, 441, 478, 508, 592, 596, 786, 829, 830, 938, 1058, 1209, 1361, 1440, 1450, 1477, 1500 | 9517639, 7841036, 8521695, 9845997, 2995888, 2856193, 6389601, 3869171, 8950928, 6948783, 7766544, 8777371, 7777698, 7957374, 8940728, 7022588, 5556256, 5209827, 11122913, 8582408, 4381217 | Slow swings of 50-400 ppt over weeks to months, often only a few quarters | Semiregular red giants; ordinary |
| 404, 723, 1240 | 5621913, 10599911, 7363468 | Faster irregular swings, 20-200 ppt | Likely giants or spotted stars; ordinary |
| 1343, 1362, 1426 | 6508710, 5545104, 11913210 | Few quarters, a slow trend or one step | Data-quantity effect |

Plots of the notable ones are in `docs/weird_full_plots/`.

## Worth Kitty's time

- **KIC 9071514**: is it a known cataclysmic variable (VSX, SIMBAD, Gaia alerts, Kepler GO target lists for Q14-17)?
  If not catalogued, it is a new dwarf nova with four years of nothing and then Kepler outbursts: a small but real
  find.
- **KIC 10841730** (optional): confirm the dips are aperture losses (target pixel files for Q7, Q9, Q11: does the
  bleed column leave the aperture?), so it can be closed.

Everything else in the top is explained. The next useful step for the search itself is the time mask from point 1
and a quarter-count correction from point 2, then a rescore; that needs no new download if the event times per
star are enough, and a features rerun (about 2 h on free runners) if not.
