"""Shared-glitch interval mask: one loader for weird_score.py and the single-event search.
Overlapping or nested intervals are merged on load, so the binary search in masked() is valid."""
import csv
import numpy as np


def merge_intervals(ivals):
    out = []
    for lo, hi in sorted((float(a), float(b)) for a, b in ivals):
        if out and lo <= out[-1][1]:
            out[-1] = (out[-1][0], max(out[-1][1], hi))
        else:
            out.append((lo, hi))
    return out


class Mask:
    def __init__(self, ivals=()):
        self.ivals = merge_intervals(ivals)
        self.starts = np.array([v[0] for v in self.ivals]); self.ends = np.array([v[1] for v in self.ivals])

    @classmethod
    def load(cls, path):
        if not path:
            return cls()
        return cls((r['start_bkjd'], r['end_bkjd']) for r in csv.DictReader(open(path)))

    def __call__(self, t):
        if not self.ivals:
            return False
        k = int(np.searchsorted(self.starts, t, side='right')) - 1
        return bool(k >= 0 and t <= self.ends[k])
