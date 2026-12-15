# ExoMiner cross-check (2026-12-15)

Asked for on 2026-12-15 ("Add ExoMiner check"). Goal: see what NASA's ExoMiner classifier says about
our candidates and about DR25 false positives, and score our own leads if practical.

## What exists

- Code: github.com/nasa/ExoMiner. The released pipeline targets TESS (TF 2.13, about 3.7 GB of
  weights through DVC/Podman). No Kepler-trained weights are released, so it **cannot score our new
  signals**: they are not DR25 TCEs and would need the full DV-style preprocessing plus Kepler weights.
- Published scores: Valizadegan et al. 2022, ApJ 926, 120, Table 3 (machine-readable). One score per
  DR25 TCE: 30,609 rows (NTP 24,780, AFP 3,538, PC 2,291). Fetched by
  `scripts/analysis/exominer_scores.sh` on analysis-run (collected/analysis/20261215T175430Z) and
  parsed by `tools/analysis/exominer_xmatch.py`.

## Our leads

| KIC | DR25 TCEs | ExoMiner on those TCEs | Our signal scored? |
|---|---|---|---|
| 7287677 | TCE 1, 18.372 d (K04815.01) | the known KOI only | no, 24.248 d signal is not a DR25 TCE |
| 7047824 | TCE 1, 24.754 d | that TCE only | no |
| 11259686 | TCE 1, 34.436 d | that TCE only | no |
| 5631257, 12166755, 10284655 | none | none | no |

So ExoMiner neither supports nor rejects any of our new signals. Nothing on the leads list changes.

## DR25 false positives that ExoMiner likes

- 4,020 DR25 KOI false positives; 3,758 matched to a scored TCE (period within 0.2%, also 2x and 0.5x).
- 74 have ExoMiner score >= 0.5. 32 of these are **CONFIRMED** planets today; 42 are still false positives.
- Of the 42: 19 carry centroid-offset flags and 15 ephemeris-match flags (ExoMiner does not see
  those well), 9 are secondary/odd-even/V-shape stellar-eclipse flags, and 4 were rejected only as
  "not transit-like": K07968.01 (0.969), K04073.01 (0.743), K00126.01 (0.663, the known KOI-126
  triple star) and K08151.01 (0.950, which also has a centroid flag).
- None of the 42 are among our 20 v2.2 new passes.

## Pixel and null checks on the three open ones (analysis-run 20261215T175850Z)

Run with `tools/analysis/diff_image_periodic.py` and `vet_null.py` (script `scripts/analysis/exominer_nt3.sh`).

| KOI (KIC) | P (d) | Difference image | Our light curve | Verdict |
|---|---|---|---|---|
| K08151.01 (8012732) | 431.5 | 1.54" offset, 167 sigma | 3 events, SNR 133 | off-target; false positive stands |
| K04073.01 (10419797) | 87.14 | 0.40" offset, 2.3 sigma; 12 sigma in pixels | 13 events, SNR 5.3; random epochs reach 6.7 | on target but not significant in our data; not a lead |
| K07968.01 (9839062) | 424.6 | 0.13" offset, 2.1 sigma; 49 sigma in pixels | 3 events, 3,800 ppm, SNR 52; light curve has other deep dips (skew -28, random-epoch max SNR 956) | on target; needs a per-event look against rolling-band and other dips before it means anything |

The DR25 flag on K07968.01 is INDIV_TRANS_SKYE (individual events fall on days with many
detector artifacts). The pixel test cannot rule that out, because those artifacts sit on the target too.
Next step: plot its three events with the neighbour-channel rolling-band flags. Literature search is
Kitty's Task 21.
