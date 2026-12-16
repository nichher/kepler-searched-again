You are reviewing a pixel-level ("difference image") check of 32 transit-like signals found in K2 data by our own
search. Goal: for each signal, decide whether the dip comes from the target star, from a neighbouring star in the
K2 target-pixel stamp, or cannot be told. These are signals of interest, not confirmed planets.

Method (code below, tools/k2/k2_pixcheck.py):
- K2 target pixel files (long cadence, ~3.98"/px). Keep QUALITY==0; for campaigns split in halves (c101/c102,
  c111/c112) only the half with more good cadences is used.
- K2 roll drift: each in-transit cadence is compared with the median of the 8 out-of-transit cadences within 1.5 d
  whose stamp light centre is closest (normalised by its scatter). Difference D = reference - in-transit; averaged
  per transit event, then over events. Bootstrap over events gives errors (diff_snr = aperture sum of mean D over
  its bootstrap scatter).
- Registration: Gaia DR3 stars within 40" (G < target G + 7, 40 brightest kept) placed by the stamp WCS; one common
  shift, one Gaussian width, one flux scale and a background are fitted to the out-of-transit image, with star
  brightness ratios fixed from Gaia G. A coarse grid of shifts comes first (campaign 11a has a known roll error).
- Dip position: one pixel-integrated Gaussian (width fixed to the registration width) fitted to the mean difference
  image; errors by bootstrap over events.
- Verdict: weak if diff_snr < 5; saturated if Kepler mag < 11.5; otherwise the dip position is compared with the
  registered target and with the nearest "capable" neighbour (one whose flux >= depth x target flux, i.e. a total
  eclipse of it could make the dip). Within max(3 sigma, 2") of the target only -> on_target; of a capable neighbour
  only -> off_target; of both -> blended; neither -> unclear. sigma includes 0.3 px for registration.

First-pass results (pixcheck_pass1.tsv below): 7 on_target, 4 blended, 4 saturated, 17 weak, 0 off_target.
Note: depth_ppm is the depth from our light-curve search; tpf_depth_ppm is the depth in the optimal-aperture sum
of the mean difference image.

Please answer, concretely and briefly (cite line numbers / function names):
1. Bugs or wrong logic in the code (anything that would give a wrong verdict). Check the time conversion
   (MJD = TIME + 54832.5, t0 is MJD), the phase/in-transit selection, the difference sign, the bootstrap, the
   registration and the "capable neighbour" test.
2. Is the verdict logic sound? What would an experienced K2 / Kepler DV vetter change (thresholds, sigma, what to
   do with saturated stars and bleed columns, blended cases)?
3. 17 of 32 are "weak" (diff_snr < 5), several with deep light-curve dips. Is the pointing-matched median reference
   the main reason? Suggest the most effective way to raise the difference-image SNR for K2 (e.g. per-pixel
   regression on the centroid/POS_CORR, using all out-of-transit cadences, local polynomial in time, weighting),
   with a short code sketch that fits this script.
4. Looking at the table: any rows whose numbers look inconsistent or suspicious (e.g. tpf_depth far from depth,
   large wcs_vs_light, huge offsets), and what each suggests.
Do not invent results; say when something cannot be told from what is given.
