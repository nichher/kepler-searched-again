# Candidate log

Single/double-transit search (priority 3) on the p10ks run (4,849 searched stars of the 10k pilot):
`tools/analysis/single_events.py` (glitch-masked with `shared_glitches.py`, DR25 TCE/KOI transits removed)
-> 529 single / 38 double events -> 409 isolated singles -> top 80 singles and 25 doubles looked at with
`tools/analysis/vet_events.py`.

## Recovered (validation)
| KIC | What | Ours | Published |
|---|---|---|---|
| 6191521 | Kepler-700 c (KOI-847 c), 2 transits, not a DR25 TCE | events MJD 55215.40 and 56321.72, P = 1106.32 d, depth ~3,800 ppm, ~15 h | P = 1106.343 ± 0.007 d, Uehara et al. 2016 (ApJ 822, 2) |

Found blind; only the known inner planet (Kepler-700 b, 80.87 d) was masked. Other periods 1106/n are
excluded by covered epochs without a dip (n = 2..24 checked).

## Open candidates (not in DR25 TCE/KOI tables; no hit in a web search; NOT yet checked against the
## published single-transit catalogues: Wang+2015, Foreman-Mackey+2016, Uehara+2016, Kawahara & Masuda 2019, Herman+2019)
| KIC | Type | Event(s) MJD | Depth | Duration | Notes |
|---|---|---|---|---|---|
| 6342758 | single | 55386.39 (Q6) | 8,340 ppm PDC / 8,640 SAP | ~6 h | clean flat-bottomed dip in PDC and SAP; no centroid shift (0.0 sigma); star is spotted (~1% variability) but the dip sits on a quiet stretch; falls on module 3 (every 4th season missing) |
| 9662267 | double | 55314.38 (Q5), 55780.58 (Q10) | 1,130 / 1,340 ppm | ~9 h | P ~ 466.2 d (233.1 d excluded: two covered epochs flat); row centroid 3.3 sigma at event 1 only, 0 at event 2; noisy star (~500 ppm) |

Next for each: stellar radius (Gaia DR3 / Berger+2020) -> planet radius; Gaia RUWE and neighbours;
secondary eclipse / odd-even (double); TESS coverage at the predicted times; the catalogues above.

## Rejected (patterns to filter automatically)
- 2-cadence dips with a quality-flagged cadence (cosmic ray / momentum dump): KIC 4551822, 9653189, 10679824.
- Whitening ringing of a very deep known eclipse days away (KIC 8056313): known-signal window now widened for MES > 30.
- Events at a data-gap edge (KIC 11651634): use the edge flag (new kr_search) or vet_events gap_near.
