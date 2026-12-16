You are reviewing a pixel-level ("difference image") check of 32 transit-like signals found in K2 data by our own
search. Goal: for each signal, decide whether the dip comes from the target star, from a neighbouring star in the
K2 target-pixel stamp, or cannot be told. These are signals of interest, not confirmed planets.

Method (code below, tools/k2/k2_pixcheck.py):
- K2 target pixel files (long cadence, ~3.98"/px). Keep QUALITY==0; for campaigns split in halves (c101/c102,
  c111/c112) only the half with more good cadences is used.
- K2 roll drift: for each transit event, every pixel is modelled on the out-of-transit cadences within 1.5 d as a
  quadratic in time plus a quadratic in the stamp light centre (cx, cy), with one round of 4-sigma clipping; the model
  is predicted at the in-transit cadences and D = model - data is averaged over them. Bootstrap over events gives
  errors (diff_snr = optimal-aperture sum of mean D over its bootstrap scatter).
- Registration: Gaia DR3 stars within 40" (G < target G + 7, 40 brightest kept) placed by the stamp WCS; one common
  shift, one Gaussian width, one flux scale and a background are fitted to the out-of-transit image, with star
  brightness ratios fixed from Gaia G. A coarse grid of shifts comes first (campaign 11a has a known roll error).
- Dip position: one pixel-integrated Gaussian (width fixed to the registration width) fitted to the mean difference
  image; errors by bootstrap over events.
- Local signal: for the target and each "capable" neighbour (flux >= depth x target flux, i.e. a total eclipse of it
  could make the dip), the sum of D within 1.5 px of the star after removing the stamp-wide median of D, with
  bootstrap SNR (target_local_snr, best_nb_local_snr). Positive = flux lost there; leftover drift at a bright star
  gives a +/- pair that mostly cancels.
- Verdict order: saturated (peak > 1.5e5 e-/s or >= 3 pixels in the peak column above 80% of peak) -> off_target if a
  neighbour's local SNR >= 5 and (target local < 1.5, or (target local < 3 or neighbour > 4x target) with the two
  >= 3 px apart) -> weak if every SNR < 5 -> on_target if target local >= 5 and neighbour < 3 -> if both >= 3:
  on/off_target only when the Gaussian dip position agrees and one local SNR is > 2x the other, else blended ->
  unclear. The Gaussian dip position is "consistent" within max(3 sigma, 2"), sigma including 0.3 px registration.

Second-pass results (pixcheck_pass2.tsv below): 10 on_target, 8 blended, 7 saturated, 5 weak, 2 off_target
(247111550: neighbour 10" away shows a clear positive blob, target only a +/- pair; 210903817: neighbour 17" away
inside the large optimal aperture, same picture). A first pass with a nearest-8-cadence median reference gave 17 weak.
Note: depth_ppm is the depth from our light-curve search; tpf_depth_ppm is the depth in the optimal-aperture sum
of the mean difference image.

Please answer, concretely and briefly (cite line numbers / function names):
1. Bugs or wrong logic in the code (anything that would give a wrong verdict). Check the time conversion
   (MJD = TIME + 54832.5, t0 is MJD), the phase/in-transit selection, the difference sign, the bootstrap, the
   registration and the "capable neighbour" test.
2. Is the verdict logic sound? What would an experienced K2 / Kepler DV vetter change (thresholds, sigma, what to
   do with saturated stars and bleed columns, blended cases)?
3. 5 of 32 are still "weak" and 7 are saturated (Kp 9.4-11.0). Is the method
   the main limit? Suggest the most effective way to raise the difference-image SNR for K2 (e.g. per-pixel
   regression on the centroid/POS_CORR, using all out-of-transit cadences, local polynomial in time, weighting),
   with a short code sketch that fits this script.
4. Looking at the table: any rows whose numbers look inconsistent or suspicious (e.g. tpf_depth far from depth,
   large wcs_vs_light, huge offsets), and what each suggests.
Do not invent results; say when something cannot be told from what is given.
