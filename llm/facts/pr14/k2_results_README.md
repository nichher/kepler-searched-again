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
