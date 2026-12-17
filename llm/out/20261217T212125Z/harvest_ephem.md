**ephem_match.py**

- **Line 60 — separation threshold is inconsistent/too large.** Default `--max-sep 600.0` arcmin is 10°, far beyond a PRF/CCD contamination radius and 20× the 30′ used by `ephem_chance.py`. With defaults, `ephem_match` reports matches across most of the Kepler FOV, while the chance control only measures the 30′ population. Fix: set the default to the intended contamination radius in arcmin (e.g. 30′ or the same-CCD limit, ~120′), or change the option to arcsec and convert; at minimum make the chance-control radius match the default.

- **Lines 86 and 99–101 — candidates/match partners silently vanish.** A candidate lacking both `ra/dec` and a `POS` entry is dropped with `continue`; likewise an other-candidate match partner without coordinates is skipped after a period/epoch match. No warning or denominator adjustment indicates this. Fix: log/count skipped KICs, or write explicit skipped rows; use candidate-row coordinates as fallback where available.

- **Line 96 vs 81 / 99–102 — inconsistent coordinate source.** For the target candidate, candidate-supplied `ra/dec` is preferred over `POS`; for an other candidate partner, `POS` is preferred if present (`if kk in pos`) even when that candidate row has its own `ra/dec`. If the two coordinates differ, the separation is asymmetric/mixed. Fix: use one documented precedence everywhere (e.g. candidate row then `POS`, as `ephem_chance.py` does).

- **Line 24 — non-finite coordinates become zero separation.** `min(1.0, c)` where `c` is `NaN` returns `1.0` in Python, so `acos` yields 0 and `sep_arcmin` returns 0 for `ra/dec = NaN`. Since `POS` parsing and candidate parsing do not reject `'nan'`, such a row can be treated as coincident. Fix: reject non-finite RA/Dec (e.g. `math.isfinite`) before calling `sep_arcmin`.

Otherwise, `match()` is correct for the stated criterion: ratio is `p1/p2` (`pp = p2*m/n`), drift uses `BASELINE*|p1-pp|/p1`, longer-period transits are folded modulo the shorter period, and the half-longer-duration window is right. `BKJD_TO_MJD = 54832.5` and the MKJD/T0–T1 handling are correct; known BKJD epochs are converted, candidate MJD epochs are not.

**ephem_chance.py**

- **Lines 9–16 and 25–31 — chance estimate is biased low.** `ephem_match` builds its match pool from known signals **plus all other candidate detections** (line 88), but `ephem_chance` counts only `known`. Any candidate–candidate contamination matches included in the real result are absent from both real and shifted counts here, so the control does not repeat the same match. Fix: construct the same pool as `ephem_match` (known rows plus other candidates with coordinates, excluding same KIC), apply the 30′ cut, and randomize the tested candidate’s epoch against that pool.

- **Line 22 — candidates without coordinates are silently omitted from the output.** `continue` produces no row and no warning; downstream statistics cannot tell skipped from zero-match candidates. Fix: emit a zero/NA row with a skip flag or print a warning with the KIC.

The shifted-epoch construction `t1 + U(0,p1)` is otherwise acceptable for the effective integer-ratio matches that can satisfy the 80% phase rule; no MJD/BKJD mix-up appears here.
