# Seven planet candidates from the Kepler data, and one on hold

These are small, repeating dips in the light of eight stars that NASA's Kepler telescope watched from 2009 to 2013. Each dip could be a planet crossing its star. We found them by searching the public data again.

**They are candidates. None is confirmed or validated as a planet.** By our own numbers about five of the seven are real planets (fewer with other planet rates, see below), and we cannot say which. For two of them (KIC 11822200 and KIC 7013575) it is close to a coin toss.

| Star (KIC number) | Orbit, days | Size, Earth = 1 | Transits | Chance it is NOT a planet (68% range) | Same, with other planet rates |
|---|---|---|---|---|---|
| 9412623 (Kepler-1618) | 11.16 | 1.4 | 106 | **8%** (1-14) | 16% |
| 5095499 | 4.295 | 1.1 | 292 | **13%** (3-23) | 23% |
| 12734396 (KOI-4303) | 17.87 | 1.4 | 71 | **17%** (9-26) | 34% |
| 7287677 (KOI-4815) | 24.25 | 1.0 | 51 | **17%** (1-36) | 51% |
| 6342145 | 4.726 | 0.6 | 204 | **23%** (15-31) | 31% |
| 11822200 | 41.05 | 1.2 | 34 | **49%** (21-82) | not run |
| 7013575 | 3.046 | 0.7 | 322 | **46%** (40-52) | 50% |

**On hold: KIC 5445873** (4.646 days, 1.5 times the size of Earth). Every third dip is about 2.5 times as deep as the rest (about 132 parts per million against 61 and 36), so the true orbit may be 13.94 days. We tested it: the data cannot tell the two orbits apart (likelihood ratio about 1), and neither simple answer fits well. In 1,478 trials, equal dips never came out this uneven by chance, yet at 13.94 days the dips in between should vanish and they do not (48 +- 13 parts per million). The odds we had worked out assume 4.646 days, so we give none. Kepler has no more data on this star; new space photometry of one deep and one shallow dip could settle it. The star also probably has a close companion that Kepler cannot separate. If the planet orbits that companion, it is larger than listed.

The full numbers, with errors, are in [candidates.csv](candidates.csv).

![Folded light curves of the seven candidates and the one on hold](candidates_folded.png)

Each panel stacks all the transits of one star. Dots are averages of the data, and the red line is a simple box model. KIC 5445873 is the one on hold.

## How the odds were made

Two things can fool us, and the table combines both.

1. **Noise that looks like a planet (false alarm).** We turned 125,144 light curves upside down and searched them with the same software. A planet's dip becomes a bump in an upside-down light curve, so whatever still passes is not a planet. For each candidate we counted the passes with a similar period, duration and strength. We found one near KIC 11822200 and none near the other six. We then compared that with the number of real planets the search should find there, using published planet rates (Hsu et al. 2019).
2. **A real dip that is not a planet of this star.** This could be a pair of eclipsing stars, or a planet around an unseen companion star. The program TRICERATOPS estimates this chance (FPP in the table file).

If the odds of the two are *a* and *b*, the combined odds are *a + b*. Total chance = (a + b) / (1 + a + b).

## Limits you should know

- **The odds depend on the assumed planet rates.** With the rates of Kunimoto & Matthews (2020) the chance of not being a planet rises to between 16% and 51% for the six we could test. That is the last column.
- **The comparison regions were drawn around the candidates.** For four of them (5095499, 7287677, 6342145, 11822200) this was also done after the first results were in. That makes the odds look better than they are.
- **Some false alarms are not understood.** A few upside-down light curves gave long dips that passed all our checks. We do not know their cause.
- **New, as far as we can tell.** On 22 December 2026 we checked the NASA Exoplanet Archive, ExoFOP, eclipsing-binary lists, Gaia and the literature, and found no earlier report of these signals. In November 2026 OpenAI described a search of about 100,000 Kepler stars by Kevin Bond that flagged more than 200 signals. We found no public list of them, so some of ours may be among them.
- **No follow-up of these signals yet.** As far as we know, nobody has made new observations to test them.

## Weak points, star by star

- **9412623:** second signal beside the known planet Kepler-1618 b. Kepler's pixels place it within about 2.3 arcseconds of the star, no better.
- **5095499:** the dip is somewhat shallower in two of the telescope's four yearly orientations. This is probably noise.
- **12734396:** a faint star 3.3 arcseconds away cannot be ruled out as the source, but it would have to dim by at least 25%.
- **7287677:** its 17% relies on extra limits on companion stars that the others do not have.
- **6342145:** every second dip looks deeper (2.8 sigma). Two eclipsing stars with twice the period could do that. We think it is noise.
- **11822200:** only 34 transits, in a period range where false alarms are hard to measure.
- **7013575:** the weakest. It passed our automatic checks in one search and narrowly failed in two others. The pixel data also pull towards an empty spot 7 arcseconds away.

## Check one yourself

```
pip install numpy scipy astropy matplotlib
python reproduce.py --lc-dir lightcurves --download
```

This fetches the public light curves (about 60 MB), measures period, time and depth, and draws the figure. To predict a transit, add whole periods to `T0_BJD_TDB` in the table file. Times are Barycentric Julian Dates (TDB).

In the table file, `depth_ppm` is the depth of the box model, `MES` is the detection strength in our search, and percentages in `*_68` columns are 68% ranges. `n_transits` is the number our search used; `reproduce.py` keeps some partly covered transits and prints slightly different counts.

## Found a mistake?

Please open an issue in this repository with the KIC number and what you see. Reports that a signal is already known, or is not a planet, are very welcome.

## Who

Nicholas Hernandez, ORCID [0009-0006-0642-0016](https://orcid.org/0009-0006-0642-0016). Prepared with the help of an AI research assistant (Claude).

This work uses public data from NASA's Kepler mission, from the MAST archive, and the NASA Exoplanet Archive.
