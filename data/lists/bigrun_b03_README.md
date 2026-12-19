# B03 list: remaining KBonus background sources (source IDs only, no results)

Built 2026-12-18 from the MAST HLSP `kbonus-bkg` source catalog
(https://archive.stsci.edu/hlsps/kbonus-bkg/catalogs/hlsp_kbonus-bkg_kepler_kepler_source-catalog_kepler_v1.0_cat.fits,
159,022,080 bytes, sha256 2e6d5a87cb90f941bdc207aef93d61847df228ae7d56ffd38d3ab9255dd30fcf, 606,900 rows).

Tool: `tools/kbonus/make_stage_list.py` (pid = 900000000 + catalog row), `--min-q 2 --seed 20261219`, then crc32(pid) order as in
`bigrun_cal_pids.txt`. Selection: KIC != TPF's own target, PSF photometry in >= 2 quarters (psf_avail), minus
- every pid in every list under data/lists (kbonus_full = all of B02 incl. the 53,797 few-good-quarters sources, pilot, stage10k,
  stage2_10k, inject25, trial400, dry20; bigrun_cal_s1..s7 and ver_s1..6 results are subsets of kbonus_full),
- every KIC of the DR25 stellar table (200,038; main run, fainv10k, fainv29k and the other KIC-target runs): all 18,280 (G<18) to
  18,463 (G<19) of them are dropped, KOI hosts included (B02 kept KOI hosts as a completeness check; B03 does not).

Sanity check: the same script with B02's settings (`--min-q 4 --gmax 18 --seed 20261218`, excluding pilot, stage10k, stage2_10k,
DR25 targets with KOI hosts kept) reproduces `kbonus_full.txt` exactly (131,784 of 131,784 pids, 0 differences).

Files
- `bigrun_b03.txt`: 21,699 sources, G < 18 (the same G cut as B02). The B03 list.
- `bigrun_b03_g18_19.txt`: 131,090 more sources, 18 <= G < 19 (optional tier; needs its own approval).
- `bigrun_b03_rows.txt`: the full make_stage_list rows (gaia id, MAST path, G, psffrac) of both files, for `KB_LIST=`
  (scripts/bigrun_star.sh looks the path up by pid).
Counts (G, quarters): G<18 q>=2: 21,699; G<18 q>=1: 68,588; G<19 q>=2: 152,789 (= 21,699 + 131,090).

Note: the catalog's per-quarter `psf_fraction_flag` is a better predictor of the runtime gate (>= 2 quarters with PSFFRAC >= 0.5)
than psf_avail: among B02 sources, those with fewer than 2 quarters of flag '1' passed the gate only ~7 % of the time. Only 6,504 of the
21,699 G<18 sources (and 80,269 of the 131,090 G 18-19 ones) have >= 2 flag-1 quarters.
