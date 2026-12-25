# Two tests of how ink shows in CT scans of the Herculaneum scrolls

Rules were fixed before the code: `RULES.md` (hash in `RULES.sha256`), later changes in `DEVIATIONS.md`.

- **A** averages known ink strokes against bare papyrus beside them, through the depth of the sheet, at 2.2, 4.3 and 9.4 µm, and asks how much shape
  and brightness each tell. `a_run.py`, `a_lib.py`
- **B** sorts letter-sized windows of a public ink picture into groups without showing the program any letters, and tests whether the averages have a
  handedness (Β, Ε, Κ and others look wrong in a mirror). `b_run.py`, `b_lib.py`
- `summary.py` applies the kill numbers. `test_a.py`, `test_b.py` run on made-up data.

Output holds numbers, average profiles and averages of at least 100 windows. No rendering, crop, position or transcription of scroll text is written.

## Data credit
Vesuvius Challenge open data, bucket `vesuvius-challenge-open-data`: PHerc0500P2, PHerc0009B, PHerc0139, PHerc0814, PHerc0841, PHercParis4 (Scroll 1).
Licence: CC BY-NC 4.0 (https://creativecommons.org/licenses/by-nc/4.0/). Credit: Vesuvius Challenge / Scroll Prize and the institutions that hold and scanned the papyri.
The average profiles and group averages here are derived from that data and carry the same licence. Scroll 1 material has a publication reserve until 25 June 2027.
