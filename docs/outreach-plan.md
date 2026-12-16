# Going public: plan only (2026-12-16)

Nothing here is published. This lists what has to be true before the project talks to the public,
and what the public material would hold.

## Before any public claim
1. False-alarm rate measured on the whole run: flipped (inverted) light curves and season-scrambled
   light curves, as DR25 did, giving the number of fake detections to expect across ~170,000 stars.
2. A survey-wide threshold from that rate (look-elsewhere), and the candidate list re-cut by it.
3. Every candidate checked against TESS (`tools/analysis/tess_check.py`), the KOI/TCE/EB catalogues
   and the literature, with the result in `candidates/README.md`.
4. Pixel-level, Gaia and transit-fit checks written up per candidate, with the code that made them.
5. One outside person reproduces at least the top candidate from the public code and data.

## Wording
- Until 1-5 pass: "signal of interest". After: "candidate". Never "planet" or "discovery"; a
  planet needs independent follow-up (spectra, imaging, or a second detection).
- Say why NASA's search could not or did not find each signal, and mark which reasons are
  confirmed (for example, a single transit) and which are best guesses.

## Material
- README: the story in one paragraph ("NASA's planet search, rebuilt to run 350x cheaper, used to
  look where the original could not"), the current status, how to reproduce.
- A short write-up (a research note, e.g. RNAAS) once the checks pass, with the candidate table.
- A landing page with one figure per candidate and the speed/cost comparison.
- Before posting anywhere, a check that no credentials or private details are in the repo history.
