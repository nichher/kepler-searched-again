# Roman commissioning data: pilot (Dec 17, 2026)

**Public data.** 53 commissioning programs are public in `s3://stpubdata/roman/public/`: L2 65 TB, L3 256 TB, L4 74 TB. L4 includes a parquet source catalog per exposure and detector, with PSF and aperture fluxes. No light-curve products exist yet.

**Time series in the public data:**
- Program 1055 ("Time series of a second crowded field"): 1,468 F146 exposures of 66 s over 34 d. The largest same-pointing block is 731 exposures over 0.71 d at about 1.4-min spacing.
- Program 1018 (LMC crowded-field time series): 648 exposures over 21 h at about 2 min.
- Program 1054 ("Early GBTDS observations"): Galactic bulge, 270 F146 exposures over 14 d at 13 pointings.

**Kepler field:**
- Program 1087 ("Kepler mega tile"): F146, 28 s exposures covering 186k of the 200k Kepler targets and 8,890 of the 9,564 KOIs.
- Program 1043: a field inside the Kepler footprint, with a median of 429 epochs over about 77 d in 8 filters. It covers 88 KOIs and 2.8k targets.
- Program 1007: covers 116 KOIs and 3.7k targets.

**Photometric precision from the L4 catalogs (program 1055, 4-px aperture):**
- About 3,900 ppm per 66 s exposure for the brightest stars.
- About 600 ppm per 1 h bin, averaging down like white noise.
- A PCA common-mode detrend changes nothing.
