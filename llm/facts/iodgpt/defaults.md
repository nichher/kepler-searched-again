# Defaults that differ from the frozen rules

The held-out score of version 3 ([v3_heldout.md](v3_heldout.md)) was made with the frozen rules. The default of the program, `--science v3.0`, uses the same
extraction, template recipe, fit and error rules, but is more careful about what goes in. **The default itself has not had a held-out test.**
`--science frozen` gives the frozen rules: it chooses the same exposures as the held-out run for all nine stars, and the same velocities within 0.0004 m/s
from the same spectra (HD 12051; `scripts/v3/frozen_check.py`, `out/v3_frozen_check.txt`).

| what | frozen | default | measured effect |
|---|---|---|---|
| distance from the star | up to 108 arcsec | up to 60 arcsec | 55 Cnc: leaves out its companion star 85 arcsec away (28 of 826 exposures). It had moved two nights by 3.1 and 1.6 m/s |
| target name | not looked at | exposures with the name of another star are left out, also for the template | 16 Cyg B: 221 of 548 exposures left out. Same 20 nights from raw frames with all defaults: d 115.08 -> 3.14 m/s (`out/v3_16cygb_default.txt`). The other 12 stars: nothing changes |
| exposure length | header card `EXPTIME` | `ELAPTIME` where `EXPTIME` contradicts the start and end stamps | seven of 336 held-out exposures get another mid-time. HD 12051: d 3.15 -> 2.99 m/s, HD 51419 2.71 -> 2.69, others less than 0.01. Largest change of a night: 1.1 m/s |
| pixel flat | any stored flat within 120 days, so it depended on what was in the cache | the night's own; if there is none, the nearest night (the earlier of two) | HD 9407 (tuning star), 15 nights, two shared flats against 15 own flats: velocities change by 1.9 m/s rms, at most 4.5 m/s; d 2.78 -> 2.57 m/s (13 nights), which is no significant gain. The gain is that the result can be repeated (`out/v3_flats.txt`) |

## How a target name is judged

Rule (`iodc/archive.py`: `classify`, `judge`), tested on 7958 exposures of the 13 stars used so far (`scripts/v3/selection_check.py`, `out/v3_selection.txt`):

1. A known name of the star is accepted. HIRES observers write HD numbers without "HD".
2. Another number of the same catalogue, or the star's name with the letter of a companion (75732B), is another star: left out.
3. Any other name cannot be judged by itself. It is accepted, with the flag `check_name`, if the exposures with that name point at the star
   (median distance up to 20 arcsec); otherwise it is left out. One pointing can be off by 50 arcsec, the median of a star's own exposures was never above 16.
4. If no exposure carries a known name of the star, the most frequent name at its position is taken as its name.

Result: 7709 kept, 249 left out. No kept exposure is listed under another star in the published catalogue. Three good exposures are lost: "186408b" is 16 Cyg B written
as the companion of 16 Cyg A. `--also NAME` lets a name in. The same exposures are chosen when only the HD number, or no name at all, is known.

What this cannot catch: another star observed under the right name, and a companion within 20 arcsec under a free name. The spectra do not help:
in the 16 Cyg nights the pieces of spectrum disagreed no more than in clean nights. Look at the names in the log.
