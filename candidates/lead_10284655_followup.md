# KIC 10284655 single transit: the two checks left open (2026-12-16)

Run on a RunPod CPU pod; the data are Kepler long-cadence light curves from the STScI S3 mirror.

## 1. Same-channel check at MJD 55990.74 (Q12, channel 34 = module 11 output 2)
`tools/analysis/same_channel_dip.py`: the depth of a 15 h window at the event time, against the same statistic at
null epochs within +-24 d, for 196 other stars on channel 34 (selected as the stars closest on the sky in the
searched lists, then kept by the channel in the FITS header) and 66 stars on the other channels of module 11.
- Target: 1,154 ppm, null sd 200 ppm (z 5.8).
- Same channel, 196 stars: median depth 0 ppm, median z 0.00, max z 2.64, 2 stars below z = -3 and none above z = +3.
- Other module-11 channels, 66 stars: none above z = +3.
So no shared dip at that time: the event is not a channel-wide or module-wide systematic. Limit: the comparison stars
are mostly faint (their depth scatter is ~3,300 ppm), so the test excludes a common dip of ~1,000 ppm only through
the median and the z distribution, not star by star.

## 2. Period limits with Gaia stellar parameters (single_periods.py, same cadence array as before)
DR25 gives rho 1.67 g/cc (K dwarf-like), Gaia GSP-Phot gives 5549 K and 1.22 Rsun. A mass is needed for rho: 0.9-1.1
Msun gives rho 0.70-0.85 g/cc (assumption). At rho 0.70 +-0.20:
- p_b0 (central transit) 253 d (181-326 d over rho 0.5-0.9), against 602 d at the DR25 central density;
- the gap limit is unchanged at 434 d and is the binding one in every case, so **P >= 434 d whatever the density**;
- at 434 d the impact parameter needed is b ~0.57 (0.43-0.69);
- share of log-uniform periods between 434 d and the vacuous limit (1,027 d) that hide every other transit: 7%, as before.
The earlier "P >= 602 d at the central density" statement therefore depended on the DR25 stellar density; with Gaia
parameters the central-transit limit drops to about 250 d and the 434 d gap limit decides.

## Status
Nothing kills it. Open: a moderate-resolution spectrum (stellar density, RV); the host mass is still assumed.
Not a planet claim.
