"""KR_SCRAMBLE=1 for export_tps.py: season-preserving year scramble, for false-alarm runs.

DR25 measured false alarms on inverted light curves and on light curves whose data were moved in
yearly blocks ("season scrambled"): a real planet's transits then no longer line up at one period,
while the spacecraft's systematics keep the season (CCD, roll angle, temperature) they came with.
This is the same idea, not DR25's exact block order: years Q1-Q4, Q5-Q8, Q9-Q12, Q13-Q16 are
reversed (year 1 <-> year 4, year 2 <-> year 3), each quarter landing in the slot of the quarter
with the same season. Q0 and Q17 stay where they are.

Each source quarter's cadences (flux, uncertainty, gaps, quality) are copied, in order, into the
destination quarter's cadence slots, which keep their own timestamps and quarter label. When the
source is longer the end is dropped; when shorter, the remaining slots become gaps."""
import numpy as np


def year_perm(perm=None):
    """KR_YEAR_PERM (4 digits, a permutation of 0123): slot year y (Q4y+1..Q4y+4) receives the data of source year
    perm[y]. Default 3210 = years reversed (the fascr10k scramble). Seasons are kept for every permutation."""
    import os
    perm = perm if perm is not None else os.environ.get('KR_YEAR_PERM', '3210')
    if sorted(perm) != list('0123'):
        raise ValueError(f'KR_YEAR_PERM must be a permutation of 0123, got {perm!r}')
    return [int(c) for c in perm]


def dest_quarter(q, perm=None):
    """Source quarter of the data that slot quarter q receives (the name is historical: for the default
    year reversal the mapping is its own inverse, so it is also where quarter q's data go)."""
    q = int(q)
    if 1 <= q <= 16:
        y, s = divmod(q - 1, 4)
        return 4 * year_perm(perm)[y] + s + 1
    return q


def scramble_cols(qtr, cols, gap_values, perm=None):
    """cols: dict name -> per-cadence array. gap_values: dict name -> value for a slot with no source
    data (e.g. present=False, flux=nan). Returns new arrays; slots outside Q1-Q16 are unchanged."""
    qtr = np.asarray(qtr)
    out = {k: np.array(v, copy=True) for k, v in cols.items()}
    ranges = {}
    for q in np.unique(qtr[qtr >= 0]):
        c = np.flatnonzero(qtr == q)
        ranges[int(q)] = (c.min(), c.max() + 1)
    for qd in range(1, 17):            # every destination slot in Q1-Q16 is rewritten
        if qd not in ranges:
            continue
        d0, d1 = ranges[qd]
        for k in out:
            out[k][d0:d1] = gap_values[k]
        qs = dest_quarter(qd, perm)            # the mapping is its own inverse
        if qs not in ranges:
            continue
        s0, s1 = ranges[qs]
        n = min(d1 - d0, s1 - s0)
        for k, v in cols.items():
            out[k][d0:d0 + n] = np.asarray(v)[s0:s0 + n]
    return out
