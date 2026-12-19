#!/usr/bin/env python3
"""Inject one box transit into a K2 dump made by tools/k2/k2_dump.py (tests of the SPSD port, private reruns).
Usage: spsd_inject.py DUMPDIR SEED SNR   -> rewrites DUMPDIR/flux.f64 and prints
  "inj <epic> P <d> t0 <mjd> dur_h <h> depth_ppm <x> ntr <k>"
Period uniform 1-15 d, duration 3 h, epoch uniform in the first period; depth for the given expected SNR
from the dump's robust 6.5 h noise (meta rmscdpp1): depth = SNR * cdpp * sqrt(6.5 / dur) / sqrt(ntransits).
Only good cadences (not in fillidx) get the dip."""
import os
import sys

import numpy as np


def main():
    d, seed, snr = sys.argv[1], int(sys.argv[2]), float(sys.argv[3])
    meta = dict(l.split(None, 1) for l in open(os.path.join(d, "meta.txt")) if l.strip())
    epic, cpd, t0m = int(meta["kic"]), float(meta["cpd"]), float(meta["t0mjd"])
    cdpp = float(meta["rmscdpp1"]) * 1e-6
    flux = np.fromfile(os.path.join(d, "flux.f64"), "<f8")
    fill = np.fromfile(os.path.join(d, "fillidx.f64"), "<f8").astype(int) - 1
    n = len(flux)
    good = np.ones(n, bool)
    good[fill[(fill >= 0) & (fill < n)]] = False
    rng = np.random.default_rng(seed)
    P = rng.uniform(1, 15)
    dur = 3.0
    t = t0m + np.arange(n) / cpd
    ep = t0m + rng.uniform(0, P)
    ph = ((t - ep + P / 2) % P) - P / 2
    intr = np.abs(ph) < dur / 48
    ntr = len(set(np.round((t[intr & good] - ep) / P).astype(int)))
    depth = snr * cdpp * np.sqrt(6.5 / dur) / np.sqrt(max(ntr, 1))
    flux[intr & good] -= depth
    flux.astype("<f8").tofile(os.path.join(d, "flux.f64"))
    print(f"inj {epic} P {P:.6f} t0 {ep:.6f} dur_h {dur} depth_ppm {depth * 1e6:.1f} ntr {ntr}")


if __name__ == "__main__":
    main()
