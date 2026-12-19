# Long-duration trial grid and shared-glitch mask: old vs new (aggregate results)

Run: workflow `longdur` (run 50408975741, 40 parts, free GitHub runners, public Kepler light curves from the STScI AWS mirror).
Code: `tools/analysis/longdur_run.py` (per-star runs), `tools/analysis/longdur_report.py` (this summary). CPU search, 1 pass, stand-in stitch (not the production stitch), so absolute rates are lower than a full run; the comparisons between configs are paired on the same stars.

Configs: A = DR25 14 durations, no mask (old). B = A + 18/21/24/30 h. C = B + glitch mask, all 146 intervals. D = B + glitch mask, mid-data intervals only (32 intervals). Threshold MES >= 7.1.

## Samples
- Injection: 482 stars, one injected transit each (P log-uniform 40-400 d, duration U(18,36) h).
- Flipped control (false alarms): 497 stars, flipped light curve, full period range P >= 50 d.
- Known planets: 116 published CONFIRMED/CANDIDATE KOIs with 15-40 h durations, P 20-800 d.

## Injection recovery, 18-36 h durations
MES measured at the injected ephemeris >= 7.1:

| duration | A old | B +grid | C +grid+full mask | D +grid+mid mask |
|---|---|---|---|---|
| 18-24 h | 59% | 76% | 73% | 76% |
| 24-30 h | 36% | 72% | 57% | 70% |
| 30-36 h | 30% | 63% | 53% | 62% |
| all | 42% | 71% | 61% | 69% |

Blind recovery (best detection in a +-2 % window matches injected P/epoch, MES >= 7.1): A 46%, B 60%, C 49%, D 58%. Paired: B gained 65 / lost 2 vs A; D gained 58 / lost 3; C gained 43 / lost 29 (not significant, p = 0.125).
Median noiseless MES of the injected signal through the whitener, ratio to A: B 1.57, C 1.29, D 1.53. At the search statistic the old grid missed 58% of injected 18-36 h signals (54% blind); the new grid cuts that to 29% (40% blind).

## Cost
- 14 -> 18 trial durations (+29 % trials). Median wall per full-range flipped search on a shared runner: A 232 s, B 299 s, C 294 s, D 299 s (+29 %).

## False alarms (flipped control, top detection >= 7.1, unvetted search statistic)
| cfg | stars >= 7.1 | of 497 | with duration > 15 h |
|---|---|---|---|
| A | 361 | 73% | 0 |
| B | 391 | 79% | 214 |
| C | 381 | 77% | 163 |
| D | 392 | 79% | 210 |

- B vs A: 30 new false alarms, 0 removed (p = 2e-9). The grid adds about 8 % more raw false alarms, all at long durations. (The absolute rate is high because this is the raw search statistic before any vetting and the stand-in stitch; it is not the pipeline's post-vetting false-alarm rate.)
- Mask effect, measured against B (grid without mask): C 32 new / 42 removed; D 15 new / 14 removed. The mask does not reduce flipped false alarms in any meaningful way (net -10 for C, +1 for D). Top MES shifts both up and down on many stars (C: up >0.5 on 149, down on 177), consistent with the mask changing the whitened data rather than removing glitch-driven detections.

## Known long-duration KOIs (116)
Blind recovery at MES >= 7.1: A 50 (43%), B 53 (46%), C 53 (46%), D 52 (45%). Gains are small and not significant (B +3/-0, p = 0.25) because most of these KOIs are already found by the old grid (their durations sit mostly at 15-20 h, where the old grid has 12 and 15 h trials) and the remaining misses are mostly low-MES or stitch-related.

## Conclusions
1. The new duration grid is worth it: injected 18-36 h signal recovery 42% -> 71% (24-36 h roughly doubled), for +29 % search time and about +8 % raw false alarms, all long-duration and handled by vetting.
2. The glitch mask, as a search-time mask, does not earn its place: no meaningful false-alarm reduction, and the full mask costs about 10 points of blind recovery. The mid-data-only mask is neutral (D ~ B). Keep the mask as a vetting flag (shared-glitch coincidence) rather than as a data cut.
3. Known-planet gain is small, so the benefit is mainly for yet-undetected long transits, not for re-finding catalogued ones.

Caveats: single injection per star, CPU 1-pass search, stand-in stitch; durations above 36 h not tested; flipped control stands in for noise only (no real long-duration events).
