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
| `blend_fetch.py` | Fetches every covering exposure's L4 catalogue for a target list (per-exposure sources within a few arcsec). |
| `blend_image.py TARGETS.csv OUT FP.json...` | PSF-subtracts each target in the L2 image, finds companions (matched filter + joint fit) and writes a 5-sigma contrast curve. `BI_FORCE=1` fits the primary at the target position and masks a saturated core and bleed trail by value. |
| `blend_report.py` | Merges the exposures: confirmed companions, TRICERATOPS-format contrast curve, blend test d*(1+10^(0.4 dKp)) <= 1 for dKp = dF146 + 0, 1, 2. |
| `inject_test.py RA DEC EXPOSURE OUT.json` | Injection-recovery test of `blend_image.py` (recovered delta-mag and completeness versus separation and contrast). |
| `koi_census.py` | Catalogue-level companion census of all KOI hosts in the Kepler tile, with optional Gaia DR3 cross-match. |
| `koi_image_census.py` | Image-level census on a sample of hosts, compared with the catalogue-level census on the same hosts. |

Results so far are summarised in `docs/roman_pilot.md`. Star-level outputs stay private.

- `bulge/`: Galactic Bulge Time Domain Survey transit pipeline (PSF photometry on L2 cutouts, kfold search, flipped control, pixel injections, vetting, cost estimate). See docs/roman_bulge.md.
