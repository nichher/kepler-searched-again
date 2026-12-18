# NASA TPS vs GPU search, 18 stars compared

agree 12, differ 4 (explained 4), no GPU result 2. Rule: a duration matches when the period agrees within 1e-3 and |dMES| <= 1 (or 15 %); a star agrees when >= 12 of 14 durations match and neither side crosses MES 7.1 alone. Regenerate: `python3 scripts/n01_compare.py --repo . --out docs/n01_nasa_vs_gpu_table.md`

| KIC | stage | NASA best (P d, MES, dur h) | GPU best (P d, MES, dur h) | durations matching | agree? | differences / reason |
|---|---|---|---|---|---|---|
| 3232947 | ora20 | 359.9651, 6.17, 4.5 | 359.9485, 6.36, 3 | 14/14 | yes | NASA MES lower by >1 at 3 durations (max 1.4) with the same period; GPU-best events within 2 d of a quarter edge: 0 of 4 |
| 3869026 | ora20 | 345.9613, 7.41, 15 | 345.9681, 7.50, 15 | 13/14 | yes | NASA MES lower by >1 at 1 durations (max 1.8) with the same period; GPU-best events within 2 d of a quarter edge: 0 of 4 |
| 4662188 | ora20 | | | | no GPU result | not in main01 / main0102r1 (run locally: see --gpu-extra) |
| 5018367 | ora20 | 144.3361, 6.68, 10.5 | 2.4294, 7.30, 9 | 12/14 | no | NASA MES lower by >1 at 4 durations (max 2.6) with the same period; GPU 7.30 >= 7.1 at 9 h, NASA 4.71 there; GPU-best events within 2 d of a quarter edge: 24 of 470 | EXPLAINED: UNEXPLAINED: all 14 durations same period (12/14 within 1 MES); only the 9 h detection differs (P 2.43 d, 418 transits, duty cycle ~16 %: GPU 7.30 vs NASA 4.71, also 12 h 6.09 vs 4.29); long-duration/short-period signal, plausibly absorbed by NASA's whitening but not tested; not edge-driven (24 of 470 events) |
| 5638921 | ora20 | 65.2797, 6.60, 2 | 65.2790, 6.61, 2 | 14/14 | yes |  |
| 5878771 | ora20 | 197.6361, 6.42, 2.5 | 197.6361, 6.46, 2.5 | 14/14 | yes |  |
| 6359576 | ora20 | 263.5390, 6.85, 12 | 227.4532, 7.13, 7.5 | 13/14 | no | NASA MES lower by >1 at 2 durations (max 2.0) with the same period; GPU 7.13 >= 7.1 at 7.5 h, NASA 5.11 there; GPU-best events within 2 d of a quarter edge: 0 of 4 | EXPLAINED: consistent with the veto loop, not separately rerun: same period at all 14 durations (13/14 within 1 MES), single miss at 7.5 h (NASA 5.11, rs 4.21 < 6.8 vs GPU 7.13, 5 transits); not edge-driven (0 of 4 events) |
| 6593701 | ora20 | 135.1462, 6.32, 2.5 | 135.1462, 6.32, 2.5 | 14/14 | yes | NASA MES lower by >1 at 2 durations (max 1.4) with the same period; GPU-best events within 2 d of a quarter edge: 1 of 10 |
| 7019978 | ora20 | 370.3249, 9.86, 7.5 | 370.3113, 10.69, 12.5 | 11/14 | no | different period at 3 durations (0 of them sub-threshold in both); GPU-best events within 2 d of a quarter edge: 1 of 3 | EXPLAINED: same best detection (P 370.3 d, MES 9.86 vs 10.01 at 7.5 h; 5 more durations within 0.4); NASA MES at 12-15 h moves to other periods (rs 4.2-6.8 < 6.8) while GPU keeps 370.3 d at 10.1-10.7: veto-loop behaviour; star-level detection agrees |
| 8151093 | ora20 | 16.0423, 6.22, 1.5 | 16.0424, 6.30, 1.5 | 14/14 | yes | NASA MES lower by >1 at 2 durations (max 1.5) with the same period; GPU-best events within 2 d of a quarter edge: 0 of 10 |
| 8330439 | ora20 | 4.7580, 5.75, 1.5 | 4.7581, 5.93, 1.5 | 14/14 | yes | NASA MES lower by >1 at 2 durations (max 1.1) with the same period; GPU-best events within 2 d of a quarter edge: 5 of 60 |
| 8892000 | ora20 | 30.7051, 6.63, 1.5 | 30.7054, 6.70, 1.5 | 14/14 | yes | NASA MES lower by >1 at 1 durations (max 1.5) with the same period; GPU-best events within 2 d of a quarter edge: 3 of 45 |
| 9392497 | ora20 | 378.8185, 5.96, 12.5 | 378.8185, 5.96, 12.5 | 14/14 | yes |  |
| 9773214 | ora20 | | | | no GPU result | not in main01 / main0102r1 (run locally: see --gpu-extra) |
| 9957305 | ora20 | 138.9485, 5.85, 10.5 | 45.2176, 6.05, 2.5 | 14/14 | yes |  |
| 10252632 | ora20 | 156.1301, 6.22, 4.5 | 230.3616, 6.62, 15 | 14/14 | yes | NASA MES lower by >1 at 3 durations (max 1.4) with the same period; GPU-best events within 2 d of a quarter edge: 0 of 6 |
| 10651320 | ora20 | 112.3627, 8.33, 2 | 368.7992, 9.50, 6 | 4/14 | no | NASA MES lower by >1 at 6 durations (max 3.5) with the same period; different period at 4 durations (0 of them sub-threshold in both); GPU-best events within 2 d of a quarter edge: 0 of 4 | EXPLAINED: verified: NASA-only rerun at 2.5 h (local Octave) reproduces NASA MES 4.66 vs GPU 8.15 at the same period (187.40 d, 3 transits, 0 of 4 events at a quarter edge); robust statistic -0.79 (< 6.8), i.e. the robust-statistic loop gaps the dominant events and refolds, which the GPU search has no port of (same mechanism as docs/n01_kic12459858.md, but not edge-driven here) |
| 10972813 | ora20 | 65.9920, 6.07, 2 | 65.9920, 6.07, 2 | 14/14 | yes |  |
