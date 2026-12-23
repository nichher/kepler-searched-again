# Six long-period planet candidates from TESS, and three on hold

NASA's TESS telescope has watched the sky near the ecliptic poles for years. We searched its public data there for small, repeating dips that come back only every month or longer. Each dip could be a planet crossing its star. Six signals are left after our checks: four candidates and two weaker ones.

**They are candidates. None is confirmed as a planet.** Some may turn out to be brown dwarfs (objects between planets and stars) or other stars.

*Status, 23 December 2026: not peer reviewed. Prepared with the help of an AI (Claude). Corrections are welcome.*

> **Corrected on 23 December 2026 after a second look at TIC 300240005 by a different AI assistant. No astronomer has reviewed it yet.**
> - **Transits:** 10 clean ones, plus 2 seen only in data with stray light (sectors 12 and 37). We had written 12.
> - **Depth:** this page did not say which depth it gave. It is the depth at mid-transit, where the star's disk is brightest. We refitted four light curves in the same way and get 0.46 ± 0.04% (was 0.45 ± 0.07%). The planet's share of the star's disk, (Rp/R\*)², is smaller: 0.39 ± 0.035%. The reviewer's 0.384% is an average over the flat bottom. The table file now has both numbers.
> - **Length:** 7.5 ± 0.3 hours from first to last contact (was 7.6 ± 0.4). **Size:** still 5.3 Earth radii, with a smaller error.
> - **Position:** we had given no numbers. They are now [below](#where-the-dip-of-tic-300240005-comes-from) and in [centroids.csv](centroids.csv).
> - **Neighbour in a list:** a star 76 arcseconds away is in a computer-made list of possible eclipsing stars. We had not said so. It is not the source.
> - **The other five:** their depths are mid-transit depths too. Refits agree within the errors, but the depth of TIC 32089427 moved from 0.41% to 0.44%. No other size, period or date changed.

| Star (TIC number) | Status | Orbit, days | Size, Earth = 1 | Dip | Length, hours | Transits seen | Heaviest it can be, Jupiter = 1 |
|---|---|---|---|---|---|---|---|
| 300240005 | **candidate** | 99.401 | 5.3 ± 0.4 | 0.46% | 7.5 | 10, and 2 in poor data | 23 |
| 357127500 | **candidate** | 115.431 | 12.0 ± 0.7 | 1.6% | 9.2 | 7 | 15 |
| 260003386 | **candidate** | 30.728 | 12.4 ± 0.9 | 0.25% | 12.1 | 34 | 25 |
| 32089427 | **candidate, period uncertain** | 370.99 or 741.98 | 11.9 ± 0.7 | 0.44% | 22.5 | 3, and part of a 4th | 23 (or 12) |
| 149253288 | weak | 80.678 | 11.5 ± 1.5 | 0.26% | 8.7 | 13 | 55 |
| 229706495 | weak | 102.606 | 10.8 ± 0.7 | 1.1% | 8.8 | 8 | 64 |

"Dip" is the depth at mid-transit. Jupiter is about 11 times as wide as Earth. The mass column uses Gaia DR4 velocities and positions together (see below). Objects above about 13 Jupiter masses are usually called brown dwarfs, and above about 80, stars.

Positions, brightness, errors, star data and transit times are in [candidates.csv](candidates.csv).

![Folded TESS light curves of the six stars](candidates_folded.png)

Each panel stacks the transits of one star. Dots are averages of the data. The red line is a simple model.

## Star by star

**TIC 300240005, 99.40 days.** The smallest one, somewhat larger than Neptune, around a star cooler and smaller than the Sun.
- For: 10 clean transits, none missing where the data are good. The dip comes from this star, not from any neighbour that Gaia lists (numbers below). Its length fits a planet on a circular orbit. It is too small to be a star or a brown dwarf, unless another star's light hides part of the dip.
- Against: the dip is shallow. The mid-transit depth runs from 0.42% to 0.49% between the four main light curves. A second, faint star too close for Gaia to separate could still be the source. Two more transits (sectors 12 and 37) fall in stray light and prove little.

**TIC 357127500, 115.43 days.** About the size of Jupiter, around a star a little smaller than the Sun.
- For: the clearest dip of all, with a flat bottom, on the star to within about 2 arcseconds. The mass limit is the tightest for a giant here.
- Against: a star 2.8 times brighter sits 44 arcseconds away and spills light into the TESS pixels. The size depends on removing that light correctly.

**TIC 260003386, 30.73 days.** About the size of Jupiter, around a star that has begun to swell (2.4 times the Sun's radius).
- For: 34 transits, and the length fits a circular orbit.
- Against: the dip is shallow for such a noisy light curve, and several transits fall in poor data. The star's size is less certain than for the others.

**TIC 32089427, 370.99 or 741.98 days.** About the size of Jupiter, around a star 1.7 times the Sun's radius.
- For: three full transits and part of a fourth, all 742 days apart, each 22 hours long.
- Against: TESS had no data at the times halfway between, so the orbit could be 371 or 742 days. The transit length fits 371 days slightly better. Shorter orbits are ruled out.

**TIC 149253288, 80.68 days. Weak.**
- For: 13 transits on the star.
- Against: the transit is only about half as long as expected for a planet crossing the middle of this star on a circular orbit. So it either crosses near the edge or has a stretched orbit. The depth is uneven, and a brown dwarf is allowed.

**TIC 229706495, 102.61 days. Weak.**
- For: 8 clear transits on the star.
- Against: Gaia's velocities of this faint star jump around more than their errors allow (a 0.5% chance). That may be noise or a sign of a heavier companion. The velocities alone set no useful limit; the mass limit rests on Gaia's positions.

## Where the dip of TIC 300240005 comes from

For each transit we subtracted the pixels during the dip from the pixels around it. What is left is an image of the missing light. We then measured where it sits.

| Transits | East, arcsec | North, arcsec | Do they agree with each other? |
|---|---|---|---|
| All 12 | +0.2 ± 0.8 | +0.9 ± 0.8 | yes, chi-squared 12.7 for 22 |
| 10 clean | +0.2 ± 0.9 | +0.1 ± 0.9 | yes, chi-squared 8.4 for 18 |

Zero is the star itself. One TESS pixel is 21 arcseconds.

**Is the method right?** We ran it on two known false alarms, where a neighbour makes the dip. It pointed to the right neighbour both times: 0.5 arcseconds from it for TOI-2168 (neighbour 22.6 arcseconds away) and 2.2 arcseconds from it for TOI-916 (40 arcseconds away). So trust the position to about 2 arcseconds, not better.

| Neighbour | Fainter by, magnitudes | Distance from the dip, in errors of 2.1 arcsec |
|---|---|---|
| 36.0 arcsec | 6.7 | 17 |
| 54.3 arcsec, south-west | 2.5 | 26 |
| 54.4 arcsec, north-east | 0.3 | 25 |
| 76.4 arcsec | 0.0 (equal) | 35 |

A second test compares how well each star explains the images. This star fits better than any of the four by at least 217 in chi-squared (about 15 sigma). The brighter neighbours show no matching dip of their own. At the 12 transit times the star at 54.4 arcseconds dimmed by 0.02 ± 0.05%, where it would need about 1.7% to be the source. The equally bright star at 76.4 arcseconds dimmed by 0.01 ± 0.04%, where it would need about 8%. The star at 36 arcseconds is too faint anyway: even going fully dark it could not make this dip.

**Depth against aperture.** The missing light levels off as the aperture grows, as it should for a dip on this star, while neighbours add steady light and make the dip look shallower: 0.44% in 1 pixel, 0.43% in 1.5, 0.39% in 2, 0.27% in 3 (averages over the dip, not corrected for the neighbours).

**What this cannot rule out:** a star closer than about 1 to 2 arcseconds, which Gaia might not list. It could be the source, or hide part of the dip and make the planet look too small. Only sharp images or spectra can test that.

## On hold

| Star (TIC number) | Orbit, days | Why |
|---|---|---|
| 420175146 | 73.705 | Real transits, but they come up to 26 minutes early or late (errors 2 to 4 minutes). Something else in the system pulls on it, and we do not know whether that is a planet or a star. |
| 306507033 | 37.834 | A fainter star 26 arcseconds away may be the source of the dips. The pixels favour the main star, but not firmly enough. |
| 141412855 | 52.541 | A star 9 arcseconds away and 3.5 magnitudes fainter fits as the source equally well. |

## Why there are no odds

We tried to compute the chance that each signal is not a planet with the program TRICERATOPS. We first tested it on known planets. With our data, it called two confirmed planets (TOI-4562 b and TOI-4600 b) false alarms. So we do not trust its numbers here and give none.

## Mass limits

Gaia DR4 lists no orbit, of any period, for any of the nine stars. We then used its single measurements to ask how heavy a companion with our period could be without being noticed.

| Star (TIC number) | Velocities only, circular orbit | Velocities only, stretched orbit (e up to 0.8) | Velocities and positions |
|---|---|---|---|
| 300240005 | 77 | 204 | 23 |
| 357127500 | 54 | 85 | 15 |
| 260003386 | 27 | 45 | 25 |
| 32089427 at 371 d | 93 | 265 | 23 |
| 32089427 at 742 d | 135 | 184 | 12 |
| 149253288 | 65 | 121 | 55 |
| 229706495 | 463 | 746 | 64 |

All in Jupiter masses, 3-sigma or 99.7% upper limits. The velocity limits were computed twice, by separate AI runs with different code, and the table shows the weaker result. The last column depends on our own model of the Gaia position data. That model gave the right answer for the known brown dwarf TOI-694 b (91 against a published 89 Jupiter masses). No limit here proves that a companion is light enough to be a planet.

## When to look in 2027

Times are mid-transit in UTC. "Best places" have the star above 30 degrees in a dark sky for at least part of the transit.

| Star | Mid-transit | Error, minutes | Best places |
|---|---|---|---|
| 300240005 | **3 Jan 20:30** | 10 | Southern Africa (second half and end), Australia (start) |
| | 13 Apr 06:06 | 11 | New Zealand (end), Chile (start) |
| | 21 Jul 15:44 | 11 | Antarctica, Dome C (all of it) |
| | 29 Oct 01:22 | 11 | South Africa (start and middle) |
| 357127500 | 2 May 06:34 | 5 | Texas and Arizona (end), Canary Islands (start) |
| | 25 Aug 16:54 | 6 | China (start), Israel (end) |
| 260003386 | 1 Jul 19:24 | 16 | Dome C (nearly all) |
| | 1 Aug 12:52 | 16 | Dome C (most, and the end) |
| 32089427 | 4 Mar 02:50 | 35 | Lasts 22 hours; needs several sites. New Zealand sees the end |
| 149253288 | 21 Jan 03:23 | 14 | Chile (middle) |
| | 1 Jul 11:55 | 15 | Dome C (all of it) |
| | 9 Dec 20:25 | 16 | Southern Africa (second half and end) |
| 229706495 | 16 May 07:01 | 18 | Arizona and Texas (middle) |
| | 26 Aug 21:33 | 19 | Israel (start), Spain (end) |

More dates are in the table file. The 4 March transit of TIC 32089427 happens at either period, so it cannot tell which one is right. The next date that can tell is about 9 March 2028. TESS is planned to return to the field of TIC 229706495 in 2027 and may catch it on 26 August or 7 December.

## How we searched

- **Stars:** 174,815 stars brighter than TESS magnitude 13.5, within about 12 degrees of the ecliptic poles, each with at least 40 TESS sectors (about 27 days each). 172,589 of them could be searched; the rest had no usable data for transits this long.
- **Data:** sectors 1 to 98 (2018 to 2025), QLP light curves from the full-frame images. We removed slow changes ourselves, because the ready-made detrended curves flatten long transits.
- **Method:** our rewrite of the search step of NASA's Kepler pipeline, run on rented graphics cards. Orbits of 30 to 100 days and 100 to 400 days, transits of 3 to 15 hours, at least three transits.
- **Checks:** odd and even transits, a second dip, shape, length, the position of the dip in the pixels, lists of eclipsing stars and known planets, and Gaia DR4.

**What was left at the end:** 28 signals passed the light-curve and pixel checks. Gaia DR4 and its velocities then showed that 14 of them are, or probably are, pairs of stars. Five more could not be decided, and we do not list them. Nine are on this page.

**Test with upside-down data:** we turned the light curves of 12,000 of the stars upside down and searched them the same way. None passed. This limits false alarms from ordinary noise to at most 44 in each period range for the whole search (95% limit), before the pixel and Gaia checks. It does not cover false alarms that only make dips, such as eclipsing stars or stray light.

**Test with known planets:** 57 listed TESS planets and candidates at these periods are around stars we searched.

| Orbit | Listed | Search saw it | Passed all our checks |
|---|---|---|---|
| 30 to 100 days | 42 | 37 | 14 |
| 100 to 400 days | 15 | 9 | 2 |

So our checks throw away most real planets, and a missing star here means nothing.

## Limits you should know

- **What we cannot find:** small planets (the smallest one here, about 5.3 Earth radii, only just passed our threshold), orbits below 30 days, planets with fewer than three transits in the data, and anything around fainter stars or away from the poles. Above 100 days, a trial recovered only 18 of 34 strong artificial planets, before the later checks.
- **Two of the six came from a second pass.** After seeing the first results, we loosened one rule that had been rejecting known planets. TIC 357127500 and TIC 260003386 were found only then.
- **New, as far as we can tell.** On 22 December 2026 we checked the TESS lists (TOI and CTOI), ExoFOP, the NASA Exoplanet Archive, the TESS mission's own detections at MAST, the variable-star index VSX, Gaia DR4 (at our periods and at twice our periods) and about 650 papers on arXiv. We found no earlier report of these signals. SIMBAD was offline, so we could not check it. Papers behind a paywall and private lists of other teams are not covered.
- **Three of the stars are in another list.** TIC 357127500, 229706495 and 420175146 are among about 900,000 stars that Kostov et al. (2025) flagged by computer as possible eclipsing binaries and did not check. That list gives no periods. They are not in its checked catalogue. TIC 300240005 is not in the list (checked by number and by position on 23 December 2026). Its neighbour TIC 300239996, 76 arcseconds away and equally bright, is. We checked that star too. It shows no dip at the candidate's transit times, at twice or half the period, or at 3/2 or 2/3 of it. We found no repeating eclipses of its own deeper than about 0.4% with periods from 0.5 to 100 days. A rarer eclipse cannot be fully ruled out.
- **No follow-up yet.** As far as we know, nobody has taken spectra or sharp images of these stars to test the signals. An unseen companion star would make the planet larger than we say.
- **Star sizes are estimates** from brightness, colour and Gaia distance.

## Check one yourself

```
pip install numpy astropy matplotlib
python reproduce.py --lc-dir lightcurves --download
```

This fetches the public QLP light curves (about 26 MB), fits period, time, depth and length, and draws the figure. Our table also uses TGLC light curves, our own from the TESS pixels, and a fuller transit model, so the numbers differ slightly. The program prints the average depth of a flat-bottomed dip. That is up to 15% less than the mid-transit depth in our table, because a star's disk is brighter in the middle. To predict a transit, add whole periods to `T0_BJD_TDB`. Times are Barycentric Julian Dates (TDB).

In the table file, `depth_ppm` is the depth at mid-transit, and `rp_over_rstar_squared_ppm` is the planet's share of the star's disk. Use the second one to work out a size. (It is usually the smaller of the two, but can be the larger one for a planet that crosses near the star's edge, such as TIC 149253288.) `n_transits` counts the transits good enough to time (for TIC 300240005, the clean ones). The on-hold star 420175146 can be up to 26 minutes away from its predicted times.

## Found a mistake?

Please open an issue in this repository with the TIC number and what you see. Reports that a signal is already known, or is not a planet, are very welcome. So are new observations.

## Who, and whose work this builds on

Nicholas Hernandez, ORCID [0009-0006-0642-0016](https://orcid.org/0009-0006-0642-0016). Prepared with the help of an AI research assistant (Claude).

- **Data:** NASA's TESS mission, from the MAST archive. Light curves by the MIT Quick-Look Pipeline ([QLP](https://archive.stsci.edu/hlsp/qlp); Huang et al. 2020, Kunimoto et al. 2021), [TGLC](https://archive.stsci.edu/hlsp/tglc) (Han & Brandt 2023) and [TESS-SPOC](https://archive.stsci.edu/hlsp/tess-spoc) (Caldwell et al. 2020). Pixels from TESScut (Brasseur et al. 2019).
- **Stars:** the TESS Input Catalog (Stassun et al. 2019), ESA's Gaia mission (DR4) and GALAH DR4.
- **Lists:** ExoFOP and the NASA Exoplanet Archive.
- **Tools:** batman (Kreidberg 2015), TRICERATOPS (Giacalone et al. 2021), and the methods of NASA's Kepler pipeline.
- **Earlier searches of the same sky:** COUNTESS ([arXiv:2606.13789](https://arxiv.org/abs/2606.13789)), a checked catalogue of planets near the northern ecliptic pole, and the TESS team's own TOI list.
