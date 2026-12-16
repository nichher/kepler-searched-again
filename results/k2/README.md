# K2 transit search: results (Dec 16, 2026)

Every K2 light curve was searched: 431,030 star-campaigns in the job list, 430,745 searched (rest failed to load),
on 10 RTX 3090s on Vast plus two smaller reruns for chunks whose results did not copy back.

Funnel:
- strong detections not in the NASA K2 planets-and-candidates table: 172 stars (strict tier: light-curve vetting pass,
  empirical z >= 10, >= 4 events, no single event > 35% of the signal, depth <= 3%, duration ratio >= 0.45)
- false-alarm test: the same search on ~40,000 flipped light curves gave 15 strong detections, all echoes of a real
  signal in the same star; 0 pure-noise detections, so the expected noise among the 172 is under ~30 (95% limit) and most likely near 0
- 79 already catalogued: confirmed planets (NASA Exoplanet Archive), TESS TOIs, SIMBAD EB*/SB*/Pl?/other, AAVSO VSX variables
- 49 with eclipsing-binary shape (odd/even depth difference or secondary eclipse >= 3 sigma)
- 6 deeper than 1% with no catalog entry
- **38 signals of interest** in `signals_of_interest.tsv` (not planets: candidates for follow-up)

Not done: Gaia DR3 neighbour/RUWE check (ESA archive timed out from GitHub runners), community K2 candidate
catalogs beyond SIMBAD (e.g. Kruse et al. 2019, Zink et al. 2021), pixel-level centroid checks.

## Deep check of the 38 (Dec 16, 2026, GitHub Actions runs 49883402476, 49886106333, 49896902753; free)

- **Published lists.** Kruse et al. 2019: none of the 38. Zink et al. 2021 (Scaling K2 IV, VizieR J/AJ/162/259 table1): 6 of the 38 at the same periods
  (245955351 7.98 d, 249217698 5.09 d, 249401470 8.91 d, 249928278 4.19 d, 211686289 4.33 d, and 250143219 12.10 d which Zink marks as a false positive).
  NASA's K2 candidates table (k2pandc) has none of the 38, but it does not hold all of Zink 2021's candidates, so it alone is not enough.
  Christiansen et al. 2022 (arXiv 2203.02087) discusses 245955351: two Zink candidates, a faint companion about 3" away in AO imaging.
- **Gaia DR3 neighbours** (GAVO gaia.dr3lite, 30" radius; ESA's archive aborted). A neighbour "could make the dip" if a 50% eclipse of it, diluted by its brightness, reaches the measured depth.
  Of the 32 not in Zink: 13 have such a neighbour within 12" (about 3 K2 pixels), 16 only between 12" and 30", 3 none.
  RUWE above 1.4 (a hint of an unresolved companion) on 249833762, 223200332, 246071434 among the 19 without a close neighbour.
- **Literature.** SIMBAD: 31 not in SIMBAD at all, 2 plain stars, 5 lookups failed (all 5 are Zink stars). OpenAlex full text: only 245955351 (Christiansen 2022) and 249780293 (a 2018 work, "Searching for Exoplanets in K2 Data", not read). arXiv: none. Semantic Scholar rate-limited; ExoFOP K2 pages unreachable (HTTP 521/404).
- **Result:** 32 of the 38 are in none of the lists checked; 19 of those have no neighbour within 12" that could make the dip.
  Not done: pixel-level centroid tests, which are what would settle the 13 with close neighbours and the 16 with farther ones.
