# Single- and double-transit search (pilot)

Why the main search cannot find these planets: NASA's TPS, and our port of it, folds at trial periods and
needs at least 3 transits (`minSesInMesCount` = 3; maximum period about half the 4-year baseline). A planet
with 1 or 2 transits in the Kepler data is never a TCE, so it never reaches `vet_periodic.py` (which in
addition fails 'one-event' when one transit carries half the signal). `tools/analysis/single_events.py`
works from the top-30 single events per duration that the catalogue run saved (`KR_SES_PEAKS=30`), but
on stars with known planets those lists are filled by the known transits, so a weak new event can rank
below the cutoff; it was never run on the full catalogue.

`st_search.py` searches the light curve directly:
- Known transits and eclipses (every catalogue signal of the star, plus a timing allowance) and the
  shared-glitch intervals are removed before detrending.
- A running median (3 d) is removed per data segment.
- Box filters of 3-20 h are run at every cadence. The noise is the robust scatter of all box means at
  that duration, so correlated noise is counted.
- Rules for single and double candidates are in the module docstring.
- `--invert` runs the flipped light curve, the false-alarm control. Flipped flares look like dips, so
  that control is conservative for single events.

`st_inject.py` injects 1-2 trapezoid transits into real host light curves (100-2000 ppm, 4-20 h, 300-900 d
apart) and records whether the search recovers them. `fetch_all.py` downloads all long-cadence quarters for
a star list from the public STScI S3 bucket.

Known-signal list: `scripts/analysis/known_signals_all.sh` now also saves confirmed Kepler planets from
`pscomppars`. Some confirmed planets are not KOIs (long-period single/double-transit and TTV planets), and
the KOI and TCE tables alone missed 39 of them.

Results (counts only; per-star results are kept privately): see the pilot report in the PR.
