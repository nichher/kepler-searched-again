Review this Python tool for correctness bugs (not style). It does multi-source PRF photometry on Kepler/K2 target pixel
files to decide which of two stars 0.3 Kepler pixels (1.2 arcsec) apart carries a periodic signal (ellipsoidal, P/2).
Check specifically:
1. PRF handling: Kepler PRF FITS (5 HDUs, CRVAL1P/CRVAL2P = column/row of each calibration PRF, CDELT1P/2P = 0.02 px
   sub-pixel sampling, array axis 0 = row, axis 1 = column). Is the interpolation/normalisation/evaluation at pixel
   centres right? Are rows/columns or x/y swapped anywhere (WCS all_world2pix returns x=column, y=row; TPF FLUX is
   (time, row, column); 1CRV5P/2CRV5P are the CCD column/row of stamp pixel (0,0))?
2. Gaia epoch propagation (BKJD -> decimal year, pmra already includes cos dec in Gaia).
3. The two-pass jitter treatment: pass 1 fits fluxes + background + gradient regressors, pass 2 median-smooths the
   gradient coefficients and refits. Could this bias the per-source P/2 amplitudes or leak signal between sources?
4. Harmonic fit and amplitude errors; combining quarters by concatenating high-passed series (phase consistency).
5. K2 transit mode (shift percadence): per-cadence shift fit with Gaia-fixed flux ratios; shifts inside transit
   and injection windows predicted from POS_CORR1/2 regressed on nearby unmasked cadences; transit_depth() local
   linear baselines. Any time-unit error (t0 is MJD, TPF TIME is BKJD = MJD - 54832.5)?
6. decorrelate(): K2 per-source quadratic regression on pointing shift + slow trend, fitted outside signal
   windows; composite faint-source column. Could either remove or create a transit-depth signal?
7. Injection test: is the leakage matrix computed correctly (cosine component of the injected period)?
List each real bug with line number and a concrete fix. Say "no bug" for items that are fine. Be brief.

Keep your reasoning short and put the findings in the answer.
