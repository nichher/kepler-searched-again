You are an independent reviewer (astronomy data analysis, Kepler pixel data, transit physics, numpy).
Find real problems; do not pad the list. Each finding: severity (critical / high / medium / low), file and
line numbers (listings are numbered), what goes wrong and for what input, and the smallest fix. Say
"verified correct" briefly for what you checked and found right. If unsure, say what test would settle it.

## Under review: candidate follow-up tools (files below)
- diff_image.py: difference image for one transit from a Kepler target pixel file (TPF): in transit
  |t-t0| < 0.4 T14, out 0.75-1.75 T14 each side, per-pixel linear trend, flux-weighted centroid of the
  positive difference, offset from the catalogue position via the TPF WCS, bootstrap errors.
- diff_image_periodic.py: the same stacked over every transit of a periodic candidate, quarters grouped by
  CCD module/output and TPF shape, source position by positive-difference centroid and by a Gaussian
  point-source fit (width fitted to the star's image), groups combined on the sky by inverse variance.
- tess_single.py: searches TESS full-frame image cutouts for another transit of a Kepler single transit,
  with injections to show whether TESS could have seen it.
- stellar_density.py: expected T14 from stellar density, period limits for a single transit, the
  gap-allowed minimum period, and a duration sanity flag.
- vet_periodic.py: vets periodic detections (odd/even, secondary, per-transit consistency, SAP/PDC,
  shape, centroid shift).

## What to check
1. Physics and statistics: T14 formula, the (1+k) term, limb darkening effects on depth, the centroid
   and point-source methods (biases at low signal-to-noise, whether the bootstrap errors are honest),
   combining quarters with different pixel orientations, WCS use and the cos(dec) factor.
2. Time systems: BKJD, MJD, BTJD conversions.
3. Data handling: quality flags, NaNs, gaps, transits at quarter edges, aperture masks.
4. Anything that could make a background eclipsing binary look like it is on the target, or the reverse.
