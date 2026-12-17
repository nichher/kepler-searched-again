Write ONE complete Python 3.12 file, `tools/analysis/glow_followup.py`, and nothing else except a short list of
assumptions after it. It will run on a GitHub runner with network access to the public Kepler S3 bucket (the same
access `vet_events.py` uses), numpy, scipy, astropy, matplotlib and astroquery. Attached for context (import from them,
do not copy them): `glow_search.py` (light curves, detrending, harmonic fits, rotation estimate), `glow_vet.py`
(the existing gates: crowding, SAP vs PDC, moment-centroid regression, spot/sideband), `diff_image_periodic.py`
(how target pixel files are fetched, grouped by season and turned into sky offsets) and `vet_events.py` (fetch, S3,
_get). `five_rows.csv` holds the five stars this is for.

Context: a "glow" signal is a sinusoidal phase curve (reflection, beaming, ellipsoidal harmonics at P and P/2) of
tens of ppm, interpreted as a close-in brown dwarf or low-mass companion. Before calling any of them a companion we
must rule out the star's own spots or pulsation and a blended neighbour.

The script: `glow_followup.py --kic K --period P [--cache DIR] [--out DIR]`, also `--candidates CSV` (columns kic,
period_d; runs each row). For each star, write `DIR/K_followup.json` and `DIR/K_followup.png`, and print one
summary line. Per star:

1. Per-year consistency. Group quarters into Kepler years (Q1-4, Q5-8, Q9-12, Q13-17). In each year fit the
   harmonics at P and P/2 jointly with the per-segment trends (use glow_search.joint_fit or harmonic_fit as glow_vet
   does), on PDCSAP and on SAP separately. Report per-year amplitude and phase of harmonic 1 and harmonic 2 with
   errors (use glow_search's red-noise factor), and a chi-square of the per-year 2-vectors against their weighted
   mean (constant signal = consistent). Also per quarter, harmonic 1 only.
2. Rotation and pulsation. Lomb-Scargle 0.1-30 d of the detrended PDC flux before any subtraction (reuse
   glow_search.rotation_estimate where it fits, and add an autocorrelation period). Report the top 3 peaks with
   power, and flags for P, P/2, 2P within 2 %. For P < 1 d also report the strongest peak above 3 c/d (pulsation).
3. Pixel amplitude image. For each long-cadence TPF quarter, per pixel, fit flux = per-segment low-order polynomial
   + c1 cos(2 pi phi) + s1 sin(2 pi phi) + c2 cos(4 pi phi) + s2 sin(4 pi phi), phi from a fixed reference epoch
   shared with the light-curve fit. Project each pixel's (c, s) onto the PDC light-curve phase of the dominant
   harmonic to get a signed amplitude image. Group quarters by season the way diff_image_periodic.py does. Per
   group: correlation of the amplitude image with the star's mean image, flux-weighted centroid of the positive
   amplitude image and a single Gaussian PSF fit (as diff_image_periodic does), converted to an east/north offset
   from the catalogue position in arcsec, with a bootstrap error over contiguous chunks of the light curve.
   Combine groups by inverse variance. Report whether the pixel amplitude is significant (>= 3 sigma).
4. Gaia neighbours. Gaia DR3 sources within 30 arcsec (astroquery.gaia or Vizier I/355/gaiadr3; fail soft if the
   service is down). For each: separation, G, delta G vs the target, RUWE, and the fractional amplitude it would need
   to produce the observed harmonic-1 amplitude given the flux ratio (ignoring aperture losses, say so).
5. A plain verdict string from these rules (state them in the docstring): "spot or pulsation" if a rotation or
   pulsation peak is at P, P/2 or 2P with power at least that of the signal, or the per-year chi2 has p < 1e-3;
   "neighbour" if the pixel offset is > 3 sigma and > 1 arcsec from the target, or a Gaia neighbour inside 8 arcsec
   needs a fractional amplitude < 0.1; "likely companion" if consistent per year, no rotation/pulsation match,
   pixel amplitude significant and on target; otherwise "still open", with the reasons.

Requirements: deterministic (fixed RNG seed); quality-0 cadences only; never crash on one bad quarter (skip it and
say so in the JSON); no global state; functions small and testable; plot = per-year amplitudes, periodogram with P
marked, and the amplitude image of the best season. Keep it under about 400 lines.
