# KBonus PSF photometry of the kept main-run candidates (Task B, 2026-12-16)

KBonus-BKG (Martínez-Palomera et al. 2023) fits a PSF model with Gaia positions to every Kepler stamp, so it gives
a separate light curve for each Gaia source on a stamp, targets included. For each kept candidate I folded the
KBonus PSF light curve (`PSF_FLAT_FLUX`, `SAP_QUALITY == 0`) of the target and of every KBonus source within
15" at our ephemeris (`tools/kbonus/fold_candidate_psf.py`). The depth error is the scatter of the same
measurement at 400 random epochs on the same light curve, so red noise is included; `max_random_snr` shows how far
that noise reaches. For a neighbour, the flux ratio to the target is compared with the ratio expected from the Gaia
G magnitudes: a ratio far above the expectation means the PSF fit cannot separate the two stars, and that
neighbour's light curve is then mostly the target's light. Table: `kept_candidates_psf.csv`.

| Candidate | KBonus source | Sep. | G | Depth (ppm) | SNR | Verdict |
|---|---|---:|---:|---:|---:|---|
| 7287677 (24.248 d) | target | 0" | 14.94 | 166 ± 19 | 8.6 | on target |
| | KIC 7287663 | 12.5" | 18.69 | no PSF flux | | can't tell |
| 11259686 Kepler-512 (18.524 d) | target | 0" | 12.61 | 164 ± 28 | 5.9 | dip seen on target, see neighbour |
| | Gaia DR3 2086940453270808704 | 1.63" | 18.56 | 36 ± 193 | 0.2 | **can't tell: KBonus does not separate it** |
| | KIC 11259704 | 9.4" | 16.09 | 104 ± 131 | 0.8 | not the source |
| | KIC 11259699 | 11.4" | 16.94 | 417 ± 676 | 0.6 | not the source |
| 12166755 (22.912 d) | Gaia DR3 2135558177388555136 | 0.18" | 16.10 | 337 ± 81 | 4.1 | can't tell |
| 11822200 (41.052 d) | target | 0" | 15.03 | 166 ± 48 | 3.5 | on target, weak |

- **7287677:** a clear dip on the target (8.6σ; random epochs reach at most 3.0σ). It agrees with the main-run depth (130 ppm) and the difference image. The only KBonus neighbour within 15" (12.5", G 18.7) has no usable PSF flux, but Gaia shows nothing closer.
- **Kepler-512 (11259686):** KBonus cannot decide the main question. The 1.63" neighbour's KBonus flux is 0.65 of the target's, against 0.0042 expected from G, and the two light curves trade flux (absolute residuals correlate at r = −0.34, slope −2.1). So the neighbour's light curve is mostly the target's light. If the neighbour were the host, its 2.1% dip would appear as only ~140 ppm (0.7σ) in its own KBonus light curve, so 36 ± 193 ppm rules out nothing. The two farther neighbours are measured reasonably (1.4–2.3× their expected flux) and are excluded as the host: they would need 2,170 and 4,750 ppm dips, which is about 940 and 3,400 ppm after their contamination, against 104 ± 131 and 417 ± 676 measured. The resolved ground-based observation in the README is still the way to settle it.
- **12166755:** Gaia has two stars 0.3" apart here (G 16.35 and 16.10). KBonus models only one, so it cannot say which star dims. The KBonus dip (337 ± 81 ppm) matches the main-run depth, but at 4.1σ it is not significant on its own (random epochs reach 6.5σ).
- **11822200:** a 166 ± 48 ppm dip on the target, consistent with the main-run 203 ppm. At 3.5σ it is not significant on its own in KBonus (random epochs reach 5.3σ). No other KBonus source lies within 15".
