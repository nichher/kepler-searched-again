# Kepler-74 b runs early in TESS data (preliminary)

Posted 2026-12-22 by Nicholas Hernandez. Not peer reviewed. The analysis, code and text were produced with Claude (Anthropic), an AI assistant.

TESS sees the transits of Kepler-74 b (KOI-200.01, KIC 6046540, TIC 137903329, P = 7.34 d) earlier than the Kepler ephemeris predicts, and the gap grows.

| Season | TESS sectors | Our separate check, minutes | Original code, minutes | NASA SPOC pipeline*, minutes |
|---|---|---|---|---|
| 2021 | 40, 41 | -24.1 +- 4.0 | -20.9 +- 4.5 | -28 |
| 2022 | 54, 55 | -33.8 +- 3.8 | -31.5 +- 3.5 | -33 |
| 2024 | 74, 75, 81, 82 | -43.3 +- 2.5 | -43.4 +- 2.2 | -43 |

All 12 transits measured in 2024 are early in the project light curve; in our own noisier aperture 11 of the 12 are.

*Season times from the project's own data-validation time-series file for sectors 14 to 86, with none of our code.

`tess_transit_times.csv` lists each transit. Single transits are noisy (errors of 4 to 16 minutes); the season averages carry the result. Reference: our linear fit to the Kepler transits only, BJD_TDB = 2454833 + 134.345774 + 7.34071420 E.

## What this does and does not show
- **Cause unknown.** An unseen massive companion pulling the star towards us is one possibility. Archival velocities drift the right way, but only at about 3 sigma, and Gaia DR4 shows no sideways motion, so the geometry would have to be lucky. A slow timing variation from another planet is not excluded.
- **Not a tidal-decay claim.**
- **Prior TESS times.** Wang et al. (2026, arXiv:2611.07427) measured TESS transits of this planet first. Their combined fit, which includes simulated future transits, favours a constant period. Their individual times were not public when this was posted, so the two sets have not been compared. We found no earlier report of the drift.
- The epoch in the TOI catalogue is about 17 minutes later than in the SPOC file it cites. We don't know why.

If you find a mistake, please open an issue.

## Files
- `tess_transit_times.csv`: epoch, sector, mid-transit time (BJD_TDB), minutes from the Kepler ephemeris, 1-sigma error, signal-to-noise, and the same from our own pixel aperture.
- `measure_times.py`, `get_pixels.py`: the separate check (needs NumPy, SciPy, batman, Astropy). They are kept as run and expect a `k74pix/` folder of downloaded pixels.

Data: Kepler and TESS (NASA), from MAST at STScI.
