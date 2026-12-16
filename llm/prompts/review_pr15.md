You are an independent reviewer for a scientific project: a rerun of NASA's Kepler transit search that has
produced candidate signals. PR 15 adds a "literature check" stage, tools/analysis/lit_check.py, that labels each
candidate signal KNOWN / EB_STAR / IN_PAPERS / NEW by asking the NASA Exoplanet Archive, ExoFOP, SIMBAD, arXiv,
OpenAlex and local catalogues whether the star, or a signal at the same period (or x2, /2, x3, /3, x4, /4 within
0.5%), is already known. It also fixes a bug in xmatch_known.py (zero-padded KIC numbers in the Kirk+2016 EB
catalogue never matched), and adds candidate tables from two independent searches transcribed from arXiv PDFs.

Find real problems; do not pad the list. For each: severity (critical/high/medium/low), file and place, what goes
wrong (a concrete input), and the smallest fix. Say "verified correct" briefly for parts you checked and found right.

Answer in particular:
1. Can a candidate that was already reported come out as NEW or IN_PAPERS? (matching logic, tolerances, aliases,
   KIC parsing, sources that silently fail, cache keys, the "?" incomplete marker)
2. Can a candidate come out KNOWN wrongly?
3. Do the verdicts in literature_check.md follow from lit_check_results.csv? Flag any claim the data do not support.
4. Are the transcribed independent-search periods plausible (look for obvious transcription errors)?
5. Anything a referee would say is missing from such a check (catalogues or searches a Kepler candidate should be
   compared against).
Keep it under 900 words.
