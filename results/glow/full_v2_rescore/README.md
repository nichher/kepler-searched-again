# Glow search v2: all 200,038 stars rescored (Dec 16, 23:30 UTC)

Shards: glowv2a, glowv2b (lines 1-106,630), glowv2d, i, j, k, l, g, m (106,631-200,038; m reran the part of d lost to the copy bug).
Command: `tools/analysis/glow_summarize.py <9 shard dirs> --out-csv passes_z100.csv --top 25` (vultr-run version).

- Status lines for all 200,038 stars: 199,995 ok, 39 no-files, 3 no-data, 1 error (network read).
- 480 passing rows at z >= 100 on 458 stars (57 quiet, 213 at a known period, 64 Kirk EBs).
- After the four sanity cuts of docs/glow_full_run.md (finite KIC mass, logg >= 3.8, 4,000-6,500 K,
  |A_ellip| and |A_refl| < 100 ppm, not a Kirk EB): 163 rows on 158 stars; 53 rows on 51 stars have no known
  KOI/TCE/EB signal, 15 of them on quiet stars.
- Most no-known rows have beaming masses of 20-80 MJ (likely non-eclipsing low-mass-star or brown-dwarf companions,
  as in the first run). Lowest implied masses: 6115528 (0.683 d), 6386677 (0.657 d), 7816243 (0.575 d),
  4451068 (0.736 d), 8911885 (3.26 d, quiet). Short-period ellipsoidal-dominated rows may be spots or pulsation.
  None is a planet claim.
