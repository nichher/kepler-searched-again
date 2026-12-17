You are checking five "glow" signals from a Kepler phase-curve search: periodic brightness changes at a fixed period that could come from a massive planet or brown dwarf (reflection, Doppler beaming, ellipsoidal) without a transit. Each JSON file is the output of `glow_followup.py` for one star; `five_rows.csv` has the original search row (fitted amplitudes in ppm, implied minimum masses, Teff, logg, Kepmag, coherence chi2, LS rotation period).

JSON fields: `amplitudes.full_pdc` / `full_sap` (A_refl = cos at P, A_beam = sin at P, A_ellip = cos at 2P, ppm, with errors), `sap_over_pdc`, per-year amplitudes and `year_chi2`/`year_dof` (year-to-year consistency of all three terms); `rotation_ls` (top Lomb-Scargle peaks, `rel` marks P, 2P, P/2); `rotation_catalogues` (failed, ignore); `pixel_map.groups` (per-season per-pixel amplitude at P: `map_over_image_in_aperture` ~1 means the variable flux sits where the star's light sits, `corr` = map/image correlation, `psf` = fitted source position of the variable flux relative to the target in arcsec with errors); `gaia` (DR3 sources within 30": separation, dG, RUWE, flux share in the aperture, and `needed_intrinsic_amp`, the fractional amplitude that source would need to cause the whole signal).

Physics to apply:
- Ellipsoidal from a companion of mass M2 around M1 at period P: A_ellip ~ alpha (M2/M1)(R1/a)^3 with alpha ~1-1.5. Reflection from a planet is at most (R_p/a)^2 * albedo. Beaming ~ 2.7 ppm (P/1 d)^(-1/3) (M1/Msun)^(-2/3) (M2 sin i / MJ).
- At P < 1 d, R1/a is large, so a companion massive enough for the ellipsoidal amplitude would usually transit or eclipse if the orbit is not near face-on. A strong cos(2P) term with no matching beaming is the classic sign of an ellipsoidal binary seen at low inclination, or of a background ellipsoidal/contact binary.
- If the strongest LS peak is at 2P and the "reflection" (cos at P) term dominates, the true period may be 2P with the signal being an ellipsoidal or rotational double wave.
- RUWE > 1.4 suggests an unresolved binary.
- A neighbour can host the signal if its `needed_intrinsic_amp` is below ~0.01-0.1 (contact binaries and ellipsoidal binaries reach a few percent; spots reach a few percent).
- A PSF offset that is significant (> 3 sigma) and consistent across seasons points off-target; an offset that flips sign between seasons/modules points to a systematic.
- Amplitudes that change strongly year to year (year_chi2 >> dof) argue for spots or systematics over an orbital signal.

For EACH of the five stars give:
1. Verdict, one of: `likely spot/rotation or pulsation`, `likely neighbour`, `likely stellar binary on target`, `still open (possible substellar companion)`.
2. Two to four sentences of reasons citing the numbers.
3. What single follow-up would settle it (e.g. RV, high-resolution imaging, TESS phase curve, a specific check).

Then one line ranking the five by how worth an RV follow-up they are. Be concise and do not invent numbers that are not in the files.
