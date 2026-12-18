# Roman commissioning-data pilot tools

These are free tools that read public Roman WFI data straight from `s3://stpubdata/roman/public/`. No sign-in is needed, and egress from the AWS Open Data bucket is free.

| Script | What it does |
|---|---|
| `s3ls.py` | Minimal S3 listing helper (urllib, no boto). |
| `inv.py` | Inventories every public program: file counts and bytes per level (L2 cal, L3 coadd, L4 catalogs) -> `inventory.json`. |
| `hdrs.py PROG DET FILT` | Reads start time, target and exposure fields from the first 60 kB of each L2 file. |
| `footprints.py PROG [FILT]` | Gets the detector footprint (`s_region`) for every L2 exposure -> `fp_PROG.json`. |
| `overlap.py STARS.csv fp_*.json` | Lists which stars (`kepid,ra,dec`) fall in the footprints, with epochs and filters. |
| `neighbours.py STARS.csv R fp_*.json` | Lists L4 catalogue sources within R arcsec of each star (separation, ΔF146, flags). |
| `fetch_cats.py PROG DET FILT OUT.npy` | Downloads the per-exposure L4 source catalogs (parquet, about 4.5 MB each) and keeps the photometry columns. |
| `build_lc.py IN.npy OUT.npz [psf_flux\|aper04_flux]` | Cross-matches the catalogs into light curves over the largest same-pointing group, with an ensemble zero point. |
| `lc_quality.py OUT.npz` | Reports precision per exposure and per 1-h bin, and runs a crude 1-h box-dip scan. |

Results so far are summarised in `docs/roman_pilot.md`. Star-level outputs stay private.
