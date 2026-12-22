You are a hostile but fair referee. A colleague claims the following about a public list of 107,875 "vanished" point sources from 1950s Palomar plates (POSS-I):
(1) about 2.5% are ordinary Gaia stars that moved since the plate was taken; (2) the cause is that the list's proper-motion correction left out the cos(Dec) factor in right ascension.
You get the two scripts and the result tables. Your job is to break the claims.
1. Check the geometry and the code line by line: pmRA convention in Gaia (does it already include cos Dec?), epochs and time step, chord-to-angle conversions, the radii, the controls, the bootstrap. Give line numbers.
2. List every alternative cause of the declination pattern and of the step near 5 arcsec, and say which of them the tables already rule out and which they do not. Consider selection effects (G range, >6 arcsec motion), a different epoch, a missing correction, a search radius in raw RA degrees, plate-scale or astrometric errors near the pole.
3. Give the two or three cheapest decisive tests that are still missing, with the numbers each hypothesis predicts.
4. Verdict for each claim: proven / well supported / plausible / wrong, in one line each, and the most careful sentence that is justified in public.
Do not be polite and do not pad. If a point is correct, say so in a few words.
