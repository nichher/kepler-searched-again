# Roman commissioning time series (tools/roman/ts)

Light curves straight from the public L4 per-exposure catalogues (s3://stpubdata/roman/public, read over HTTPS).
Write-up: docs/roman_timeseries_pilot.md.

| Script | Purpose |
|---|---|
| rcat.py | Reads only the needed parquet columns over HTTP range requests (about 8 requests per catalogue). |
| footers.py | Footer-only scan of a program's catalogues: footprint (s_region), start time, exposure time, pointing. Needs ROMAN_INV=inventory.json from ../inv.py. |
| sel_cats.py | Picks the catalogues whose footprint contains a target list. |
| fetch_reduce.py | Fetches the selected catalogues and keeps only rows near the targets plus the brightest unflagged stars. |
| an43.py | Program 1043. Per-filter light curves of KOI hosts, transits predicted from Kepler ephemerides (with propagated sigma_T), per-filter depths, chromaticity chi2 and blue/red ratio, and a neighbour test. A_SHIFTS=N adds N shifted-ephemeris controls. |
| ts_det.py | Programs 1054 and 1055, one detector. Cross-match, frame rejection, zero point, 3-vector PCA detrend, PSF or aperture photometry per star, single-event box scan plus BLS (dense cadence), flipped-light-curve controls, per-event diagnostics (odd/even, secondary, centroid, same-time systematics, neighbours within 3"), and injection-recovery (TS_INJ=1). |
| anB.py | Aggregates ts_det outputs. Applies the same vetting cuts to real and flipped events, and reports precision and completeness. |
| xmatch_var.py | Cone-matches positions to Gaia DR3 variability, VSX and OGLE-IV bulge eclipsing binaries on VizieR. |

Memory: crowded detector groups (M13 core in 1055 detector 2 and the October block of detector 14) need
TS_MAGMAX and fewer workers to stay under 8 GB.
