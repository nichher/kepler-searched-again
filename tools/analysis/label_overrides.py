#!/usr/bin/env python3
"""Disposition overrides for vetter regression / scorecard truth sets.

data/known/label_overrides.csv lists KOIs whose archive disposition is known to be wrong from later published
work (for example a Gaia DR4 spectroscopic orbit at the transit period showing a stellar companion). Truth-set
readers call apply() so a 'confirmed planet' that is really an eclipsing binary is scored as a false positive.
Rows match on kic and period (fractional tolerance 1e-4) or on the KOI name.

Usage as a script: label_overrides.py TRUTH.csv OUT.csv  (columns kic, period_d, disposition[, koi])
"""
import csv
import os
import sys

DEFAULT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data', 'known', 'label_overrides.csv')


def load(path=DEFAULT):
    with open(path, newline='') as fh:
        return [r for r in csv.DictReader(fh) if r.get('kic', '').strip()]


def _match(row, ov):
    try:
        if int(float(row['kic'])) != int(ov['kic']):
            return False
    except (KeyError, ValueError):
        return False
    koi = (row.get('koi') or '').strip()
    okoi = (ov.get('koi') or '').strip()
    if koi and okoi:                      # both named: the names decide, never the period
        return koi == okoi
    try:
        p, q = float(row['period_d']), float(ov['period_d'])
    except (KeyError, ValueError):
        return False
    return q > 0 and abs(p / q - 1) < 1e-4


def apply(rows, overrides=None):
    """Return (rows with dispositions overridden, number changed). Input rows are not modified."""
    ovs = load() if overrides is None else overrides
    out, n = [], 0
    for r in rows:
        r = dict(r)
        for ov in ovs:
            if _match(r, ov) and r.get('disposition') != ov['new_disposition']:
                r['disposition'] = ov['new_disposition']; n += 1
                break
        out.append(r)
    return out, n


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    with open(sys.argv[1], newline='') as fh:
        rd = csv.DictReader(fh); rows = list(rd); fields = rd.fieldnames
    rows, n = apply(rows)
    with open(sys.argv[2], 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=fields); w.writeheader(); w.writerows(rows)
    print(f'{n} dispositions overridden', file=sys.stderr)


if __name__ == '__main__':
    main()
