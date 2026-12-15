# Candidate log

Single/double-transit search (priority 3) on the p10ks run (4,849 searched stars of the 10k pilot):
`tools/analysis/single_events.py` (glitch-masked with `shared_glitches.py`, DR25 TCE/KOI transits removed)
-> 529 single / 38 double events -> 409 isolated singles -> top 80 singles and 25 doubles looked at with
`tools/analysis/vet_events.py`.

## Recovered (validation): all three of the top-ranked events are published long-period candidates
| KIC | Ours | Published |
|---|---|---|
| 6191521 (Kepler-700 c, KOI-847 c) | 2 transits, MJD 55215.40 and 56321.72, P = 1106.32 d, ~3,800 ppm, ~15 h | P = 1106.343 d (Uehara+2016, ApJ 822, 2); P = 1106.238 d, t0 = 382.951 BKJD, 9.6 R_earth (Kawahara & Masuda 2019, Table 3) |
| 9662267 | 2 transits, MJD 55314.38 and 55780.58, P = 466.19 d, ~1,230 ppm, ~9 h | P = 466.192 d, t0 = 481.886 BKJD, ~4.4 R_earth (Kawahara & Masuda 2019, Table 3, clean sample) |
| 6342758 | 1 transit, MJD 55386.39, 8,340 ppm, ~6 h; our coverage test allows only P >= 272.6 d | t0 = 553.896 BKJD, P ~ 1.4 (+0.7/-0.3) x 10^3 d, 12 R_earth, b = 0.96 (Kawahara & Masuda 2019, Table 5: flagged, grazing or too large) |

Kawahara & Masuda 2019 = "Transiting Planets near the Snow Line from Kepler. I. Catalog", AJ 157, 218
(arXiv:1904.04980): 67 candidates with P >~ 2 yr. Times agree with ours to < 0.01 d.
None of these is new; they validate the single/double finder end to end (timing, depth, period).
To find new ones: cross-match every candidate against Kawahara & Masuda 2019, Uehara+2016,
Foreman-Mackey+2016, Wang+2015 (Planet Hunters) and Herman+2019 before looking further.

## Rejected (patterns to filter automatically)
- 2-cadence dips with a quality-flagged cadence (cosmic ray / momentum dump): KIC 4551822, 9653189, 10679824.
- Whitening ringing of a very deep known eclipse days away (KIC 8056313): known-signal window now widened for MES > 30.
- Events at a data-gap edge (KIC 11651634): use the edge flag (new kr_search) or vet_events gap_near.

## Self-lensing search (flipped light curves), p10ki2: 4,349 searched stars
- 2,252 stars (52%) have a periodic brightening detection; 409 robust (>= 3 events, MES without the
  largest >= 7.1); NASA's DR25 inverted run has TCEs on 231 of these stars (5.3%, its vetoes remove most);
  157 overlap, 105 at the same period (or 2x, 1/2x, 3x, 1/3x).
- Kept P > 10 d with consistent events (MES w/o largest >= half the MES): 184; no event in a shared
  glitch interval (normal + flipped glitch lists): 53; no event time shared with another candidate: 26.
- Top 6 by eye (plots/selflensing_top6_p10ki2.png): one detached EB (9851142, events are the ringing next
  to deep eclipses), three repeated stellar flares (6697041, 5094011, 4136992: fast rise, slow decay),
  two pulsating/variable stars. No self-lensing-like pulse (symmetric, flat-topped, few hours, ~0.1%).
- Needed next: a symmetry test (flares rise faster than they fade), removal of stars with known EB or
  DR25 TCE periods near the event times, and a variability veto, before looking at the rest.

### Shape test (tools/analysis/slb_shape.py, written by Kitty, reviewed and run by Claude)
On KOI-3278 + all 26 filtered candidates (candidates/slb_candidates_p10ki2.csv): KOI-3278 slb-like;
flare 9, variable 11, eb 1, unclear 3, slb-like 2 (KIC 11299616, 5788354). By eye: 11299616 has one
~1,000 ppm, ~1 h brightening with data (MJD 55256.8); its other predicted events fall in gaps or show
nothing (55605.0), so it is effectively a single short event (a small flare is as likely); 5788354 is
a variable star (the "pulses" are bumps in its wiggles). No self-lensing candidate from the first 4,349
stars. Tool improvement: require >= 2 events with data and a visible pulse in each.
