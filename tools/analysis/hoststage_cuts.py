#!/usr/bin/env python3
"""Host-stage survivors (MES 6.5-7.1) scored by the second vetter: real vs flipped (inverted-light-curve) survivors above
a probability cut, with the flipped count scaled to the real sample's star count and an exact one-sided 95 % Poisson upper
bound on the expected flipped count (scaled the same way).

  python3 hoststage_cuts.py --real scores_N.csv --flipped scores_I.csv --stars-real 3060 --stars-flipped 2448

Inputs are second_vetter.py score outputs (column p_planet; scored out-of-fold). The survivor rows themselves
(vet_periodic metrics + folded views of the host-stage detections) are private candidate data and are not in the repo;
the numbers this prints are therefore not reproducible from the branch alone. The cut is read off the same rows it is
reported on, so it is in-sample unless the rows are split by star first."""
import argparse
import pandas as pd
from scipy.stats import chi2


def upper95(k):
    """exact one-sided 95 % upper limit of a Poisson mean given k observed"""
    return chi2.ppf(0.95, 2 * (k + 1)) / 2


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--real', required=True); ap.add_argument('--flipped', required=True)
    ap.add_argument('--stars-real', type=int, required=True); ap.add_argument('--stars-flipped', type=int, required=True)
    ap.add_argument('--cuts', type=float, nargs='*', default=[0.5, 0.6, 0.7])
    a = ap.parse_args()
    r = pd.read_csv(a.real)['p_planet']; f = pd.read_csv(a.flipped)['p_planet']
    s = a.stars_real / a.stars_flipped
    print(f'real {len(r)}, flipped {len(f)} (scale x{s:.3f}); medians real {r.median():.2f} flipped {f.median():.2f}')
    print('cut  real  flipped  flipped_scaled  95%_upper_scaled')
    for c in a.cuts:
        nr, nf = int((r >= c).sum()), int((f >= c).sum())
        print(f'{c:.1f}  {nr:4d}  {nf:7d}  {nf * s:14.2f}  {upper95(nf) * s:16.2f}')


if __name__ == '__main__':
    main()
