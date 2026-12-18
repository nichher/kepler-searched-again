# Roman companion census of Kepler Objects of Interest (Dec 18, 2026)

Aggregate results only. No star-level results or private candidate names are in this repo.

**Data.** Roman program 1087 ("Kepler mega tile", F146, 28 s, about 0.11 arcsec per pixel), read from the public AWS bucket `s3://stpubdata/roman/public/` (no egress cost). Code: `tools/roman/blend_fetch.py`, `koi_census.py`, `blend_image.py`, `koi_image_census.py`, `inject_test.py`. All numbers below use F146 as a stand-in for the Kepler band. Kp - F146 is not measured; for red companions it is positive, so the blend bounds below are given for dKp = dF146, +1 and +2.

## 1. Catalogue-level census (all KOIs with coverage)

The census uses the per-exposure L4 source catalogues. A companion is a source 0.3-4 arcsec from the host, S/N >= 7, seen in every exposure of the host (at least 2).

- 5,283 KOI host stars have a catalogue entry; 3,056 of them have at least 2 exposures and so can be censused (3,539 KOIs).
- 1,298 of those 3,056 hosts (42.5%) have at least one companion; 1,919 companions in total (8 inside 1 arcsec, 192 at 1-2 arcsec, 1,719 at 2-4 arcsec).
- KOIs with at least one catalogue companion: confirmed 374 of 1,032 (36.2%), candidates 319 of 800 (39.9%), false positives 788 of 1,707 (46.2%).
- KOIs where the brightest companion is bright enough to produce the observed depth, d (1 + 10^(0.4 dKp)) <= 1:

| Disposition | dKp = dF146 (most favourable) | dKp = dF146 + 1 | dKp = dF146 + 2 |
|---|---|---|---|
| Confirmed (1,032) | 311 (30%) | 264 (26%) | 206 (20%) |
| Candidate (800) | 290 (36%) | 251 (31%) | 213 (27%) |
| False positive (1,707) | 526 (31%) | 462 (27%) | 380 (22%) |

These are upper bounds on blend potential, not probabilities. A "can host" companion needs an eclipse of tens of percent when dKp is small, and many hosts have companions only at 2-4 arcsec.

An earlier version of this census divided by all KOIs with a catalogue entry rather than by the hosts that can be censused (at least 2 exposures); that gave fractions about 1.8 times too low (20%, 24% and 26%) and is superseded by the numbers above.

**The catalogue misses close companions.** The L2 catalogues do not deblend close pairs. Checked against the 66 companions inside 1 arcsec of the Furlan et al. (2017) Kepler high-resolution imaging sample, the catalogue recovers none; it recovers 14 of 42 at 1-1.5 arcsec, 111 of 188 at 1.5-2.5 arcsec and 412 of 691 at 2.5-4 arcsec. Astrometry and photometry of the matches agree (separation 0.005 +- 0.09 arcsec, position angle 0 +- 2 deg, delta-mag -0.04 +- 0.63). The image pipeline (section 3) recovered 16 of 17 Furlan companions within 4 arcsec in a 15-star test, including one at 0.92 arcsec.

## 2. Gaia DR3 comparison

Gaia DR3 sources within 6 arcsec of 8,168 of the 8,215 KOI hosts (the other hosts returned no row), matched to Roman companions at 0.4 arcsec after moving Gaia positions to the Roman epoch with the DR3 proper motions.

- Of 1,908 Roman companions on hosts with a Gaia primary, 655 (34%) have a Gaia DR3 counterpart and 1,253 (66%) do not.
- The fraction missing from Gaia depends almost entirely on brightness: 3% of companions with F146 < 19 (12 of 411), 29% at 19-20, 74% at 20-21, and 98% or more fainter than 21. In terms of contrast, 7% of companions with dF146 < 2 and 12% at 2-4 are not in Gaia, against 62% at 4-6 and 98% at 6-8.
- Of 799 companions with F146 < 20.5 (roughly Gaia's completeness limit), 176 (22%) are not in Gaia DR3: 34 of 178 inside 2 arcsec and 142 of 621 at 2-4 arcsec. These are the ones that can matter for a blend and that Gaia-based false-positive work cannot see; the inner ones are the more important.
- Only 8 catalogue companions lie inside 1 arcsec (1 of them not in Gaia), so the catalogue cannot say anything about Gaia completeness for the close companions that matter most; see section 3.

## 3. Image-level census inside 2 arcsec

`blend_image.py` fits an empirical PSF to the L2 image, subtracts the host, searches the residual with a matched filter, refines with a joint fit and writes a 5-sigma contrast curve. It was run on a sample of KOI hosts in the 80 most KOI-dense exposures: 196 hosts, 56 images, 165 hosts with a usable exposure, 120 with at least 2 usable exposures. The sample is representative in catalogue-level terms (41% of sampled hosts have a catalogue companion, against 42.5% of all censusable hosts) but is 88% false-positive KOIs, so the confirmed and candidate subsets (3 and 12 KOIs) are too small to quote.

Almost all hosts are saturated in 28 s exposures (98% for Kp 15-16), so the core and bleed trail are masked and the F146 PSF residual of a saturated star shows a ring of knots at 1.2-1.7 arcsec. That zone is not searched for saturated hosts (sources there with dF146 > 4 are discarded) and results use companions seen in at least 2 exposures.

| Zone, on the same 120 hosts | Image | Catalogue |
|---|---|---|
| 0.3-1.2 arcsec | 21 hosts (17.5%, 68% CI 14-21%) | 1 host (0.8%) |
| 1.7-4 arcsec | 65 hosts (54%, 50-59%) | 48 hosts (40%, 36-45%) |
| 0.3-4 arcsec (ring zone excluded for saturated hosts) | 76 hosts (63%, 59-68%) | 49 hosts (41%, 36-45%) |

So the catalogue-level host fraction (42.5%) understates the Roman-detectable companion fraction within 4 arcsec by about 1.5 times: the corrected estimate is about 60% of KOI hosts (image-level, 68% CI 59-68% on the sample), and about 15-20% of hosts have a companion inside 1.2 arcsec, a zone the catalogue sees essentially not at all. For the same KOIs in the sample, 64% (82 of 128) have an image companion against 41% in the catalogue.

Cautions:
- Most companions are faint chance alignments (image detections go to dF146 of about 8 at S/N 5-7). The physically relevant subset is dF146 < 6: 63 of 120 hosts in the image census against 34 in the catalogue.
- 20 hosts have a 1.7-4 arcsec companion in the images that the catalogue missed (median S/N 14); some may be residual PSF structure of a saturated host. A second round of validation of these against deeper data has not been done.
- The 15-20% inside 1.2 arcsec should be read as an upper range until the inner detections are checked against independent high-resolution imaging; that check has been done for 15 stars only.
- Hosts with an unsaturated primary are only 6 of 120; most of the result rests on saturated-host fits.
- Per-KOI "can host" fractions from the image sample are not given: the sample is dominated by deep false positives.

## 4. Validation of the image pipeline

Independent reviews of the code (two LLM reviewers) and an injection-recovery test were used; verified findings are fixed in `tools/roman`.

- **Dilution formula (fixed).** The required eclipse on a companion is d_obs (F_p + F_c) / F_c = d_obs (1 + 10^(0.4 dKp)), not d_obs 10^(0.4 dKp). It matters for dKp below about 3.
- **Red companions (fixed).** dKp = dF146 + 1 was labelled conservative; for late-M and reddened background companions Kp - F146 is 2-3 mag, so a +2 bracket was added.
- **Gaia match never ran (fixed).** `len(sys.argv) > 5` in `koi_census.py` was always false, so the cross-match was dead code in earlier runs; any "not in Gaia" counts before this fix did not come from that code. The Gaia positions are now propagated with proper motion to the Roman epoch.
- **Contrast curve normalisation (fixed from injection test).** Injected point sources of known flux and position were recovered in a real exposure with an unbiased delta-mag (within 0.1 mag for dF146 of 3-5 at 0.8-3 arcsec; the bias grows only near the detection limit). The 5-sigma contrast curve, however, divided by the compact-kernel flux fraction (about 0.65) and was 0.4-0.5 mag conservative from 0.8 to 3 arcsec. The factor is now removed from 0.6 arcsec outwards. Inside 0.5 arcsec the single-star fit absorbs part of a companion and the old curve was optimistic by more than 1 mag at 0.4 arcsec (a 4-5 mag companion at 0.4 arcsec was found only 25% of the time), so the curve now starts at 0.5 arcsec and keeps the conservative factor between 0.5 and 0.6 arcsec.
- **Review claims that did not hold.** The filter field of the exposure name is parsed correctly (`..._wfi01_f146_cal.asdf`, field -2 is the filter), so the census did not run on an empty table; the exposure de-duplication does not double count.
- **Fixed-position-angle residuals.** The ring rule (three or more detections at 1.25-1.65 arcsec) was extended with an empirical list of residual position angles. Residuals of a saturated star are not always flagged in the data-quality plane: a bleed trail with no saturation flag was found for one host, so a forced-primary mode masks the bright core by value (`BI_FORCE=1`).

## 5. What this does and does not show

- Roman detects companions the Kepler Input Catalog and Gaia cannot: about 1 in 6 hosts has a companion inside 1.2 arcsec (upper range), and about 22% of companions with F146 < 20.5 have no Gaia DR3 counterpart.
- It does not measure the Kepler-band contrast; the can-host fractions are bounds.
- It does not resolve companions inside about 0.5 arcsec, or inside about 1-2 arcsec of the heavily saturated hosts where the core and trail are masked.
- Single-epoch astrometry cannot say whether a companion is bound. A companion bright enough to host a signal still needs Kepler-band contrast (or follow-up imaging) to be tested.
