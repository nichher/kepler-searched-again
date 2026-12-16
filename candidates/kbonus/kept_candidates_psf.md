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

## The other new main06–09 passes under 50 d (`under50_passes_psf.csv`)

The same check on the other 24 new short-period passes (27 rows; 9291618 has no KBonus light curve). Verdict rules:
- **Target:** "on target" needs KBonus SNR ≥ 3 and above the largest random-epoch SNR. Otherwise the dip is reported as seen but not significant, or as too shallow for KBonus.
- **Neighbour:** if KBonus gives it more than 3× the flux its G predicts, it is "can't tell". Otherwise it is "not the source" when its measured dip falls more than 3σ below the dip it would need as the host (the main-run depth × target/neighbour flux, diluted by any extra flux KBonus gives it).

This is KBonus photometry only. It does not replace Kitty's per-star triage (Task 25).

- **On target in KBonus (12):** 4489997, 6853172, 9597357, 7604328, 7619120, 8538964, 11393248, 8766360, 5703010, 9508620, 7108883, 3120726. Their KBonus depths agree with the main-run depths.
- **Neighbours excluded as the source:** at least one near each of 4489997, 9597357, 7604328, 7188178, 11673668, 7592165, 7619120, 7449151, 8766360, 7108883, 3120726.
- **KBonus can't separate the neighbour:** 9412623 (G 18.6 at 5.5"), 7449151 (G 18.4 at 8.1"), 3120726 (KIC 3238799 at 10.4").
- **Too shallow for KBonus:** 9412623, 10121344, 8867434, 11673668, 7592165, 3357002, 8801761, 12060513 and 7117330 (all at or below ~60 ppm, or noisy). KBonus gives no verdict on these.
- **Flag: 7258889 (44.84 d, 35,000 ppm in the main run): KBonus shows no dip at all,** in either the flattened or the raw PSF flux. 82 good in-transit cadences, and the median in transit is +0.03 %, where a 3.5 % eclipse would be obvious. Either the main-run signal comes from flux that KBonus assigns to another source, or it is an artifact of the standard light curve. Check the per-transit PDC data before keeping it.
