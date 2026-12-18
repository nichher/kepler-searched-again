#!/usr/bin/env python3
"""Rank inverted-search detections (brightening pulses) as self-lensing-binary (SLB) candidates.

Input: vetted detection CSVs from an inverted (flipped) light-curve search: in the flipped light curve a
brightening pulse is a dip, so depth_ppm > 0 there is a brightening of that size in the real light curve.
Physics (white dwarf of mass Mw orbiting a star of mass Ms, radius Rs, period P; Agol 2003, Kruse & Agol 2014):
  a     = (G (Ms + Mw) P^2 / 4 pi^2)^(1/3)
  R_E   = sqrt(4 G Mw a) / c                      (Einstein radius at the star, lens-source distance a)
  pulse fractional brightening ~ 2 (R_E / Rs)^2  (R_E << Rs, uniform source; minus WD occultation, small)
  duration ~ P Rs / (pi a) * sqrt(1 - b^2)        (crossing time of the stellar disc)
A detection is consistent when its depth lies in the band given by Mw = 0.4-1.2 Msun (with a factor-2
allowance for limb darkening / impact parameter / dilution) and its duration lies between 0.3x and 1.3x the
central crossing time.
Also drops: pulses whose individual events fall mostly in shared-glitch intervals, stars with known signals
(KOIs, TCEs, Kirk EBs) unless they are known SLBs, and detections with fewer than 2 events.
Outputs a ranked CSV (kic, P, ep, dur, nev + diagnostics) that slb_shape.py can read directly.
Usage: slb_filter.py STELLAR.csv GLITCH.csv KNOWN.csv SLB_KNOWN.txt OUT.csv DET.csv [DET.csv ...]
"""
import csv, math, sys

G, C, MSUN, RSUN, DAY = 6.674e-11, 2.998e8, 1.989e30, 6.957e8, 86400.0
BKJD_TO_MJD = 54832.5


def load_stellar(p):
    out = {}
    for r in csv.DictReader(open(p)):
        try:
            R, logg = float(r['radius']), float(r['logg'])
        except (ValueError, KeyError):
            continue
        if not (R > 0 and math.isfinite(logg)):
            continue
        M = 10 ** logg / 100.0 * (R * RSUN) ** 2 / G / MSUN      # logg in cgs -> SI g = 10^logg / 100
        out[r['kepid']] = (M, R, float(r.get('kepmag') or 'nan'))
    return out


def expected(P_d, Ms, Rs, Mw):
    a = (G * (Ms + Mw) * MSUN * (P_d * DAY) ** 2 / (4 * math.pi ** 2)) ** (1 / 3)
    RE = math.sqrt(4 * G * Mw * MSUN * a) / C
    amp = 2 * (RE / (Rs * RSUN)) ** 2
    dur_h = P_d * 24 * Rs * RSUN / (math.pi * a)
    return amp * 1e6, dur_h, a / (Rs * RSUN)


def main(argv):
    stellar, glitch_p, known_p, slbk_p, out_p, dets = argv[1], argv[2], argv[3], argv[4], argv[5], argv[6:]
    st = load_stellar(stellar)
    gl = [(float(r['start_bkjd']) + BKJD_TO_MJD, float(r['end_bkjd']) + BKJD_TO_MJD)
          for r in csv.DictReader(open(glitch_p))]
    known = {r['kic'] for r in csv.DictReader(open(known_p))}
    slbk = {l.strip() for l in open(slbk_p) if l.strip() and not l.startswith('#')}
    rows, drop = [], {}

    def d(k):
        drop[k] = drop.get(k, 0) + 1

    seen = set()
    for f in dets:
        for r in csv.DictReader(open(f)):
            key = (r['kic'], r['period_d'], r['epoch_mjd'])
            if key in seen:
                continue
            seen.add(key)
            try:
                P, ep, dur, dep = float(r['period_d']), float(r['epoch_mjd']), float(r['duration_h']), float(r['depth_ppm'])
                ntr = int(float(r.get('n_tr') or 0)); snr = float(r.get('snr') or 'nan')
            except ValueError:
                d('unparseable'); continue
            kic = str(int(float(r['kic'])))
            if not (P > 0.05 and math.isfinite(P) and math.isfinite(ep)):
                d('bad period/epoch'); continue
            if not (dep > 0 and math.isfinite(snr) and snr > 0):
                d('not a brightening'); continue
            if ntr < 2:
                d('fewer than 2 events'); continue
            if kic in known and kic not in slbk:
                d('known signal on star'); continue
            if kic not in st:
                d('no stellar params'); continue
            Ms, Rs, kp = st[kic]
            if not (0.1 < Ms < 3 and 0.1 < Rs < 4):
                d('stellar params out of range'); continue
            lo, dur0, aR = expected(P, Ms, Rs, 0.4)
            hi, _, _ = expected(P, Ms, Rs, 1.2)
            if not (lo / 2 <= dep <= hi * 2):
                d('depth not lensing-like'); continue
            if not (0.3 * dur0 <= dur <= 1.3 * dur0 + 0.5):
                d('duration not crossing-time-like'); continue
            # events in shared-glitch intervals (the span of the light curve is ~MJD 54964-56424)
            n_ev = n_gl = 0
            t = ep
            while t > 54964:
                t -= P
            t += P
            while t < 56424:
                n_ev += 1
                if any(s - dur / 48 <= t <= e + dur / 48 for s, e in gl):
                    n_gl += 1
                t += P
            if n_ev == 0:
                d('no events in span'); continue
            if n_gl / n_ev > 0.5:
                d('events mostly on shared-glitch dates'); continue
            rows.append(dict(kic=kic, P=P, ep=ep, dur=dur, nev=ntr, depth_ppm=dep, snr=snr,
                             exp_depth_lo=round(lo, 1), exp_depth_hi=round(hi, 1), exp_dur_h=round(dur0, 2),
                             a_over_R=round(aR, 1), Mstar=round(Ms, 2), Rstar=round(Rs, 2), kepmag=kp,
                             glitch_events=n_gl, known_slb=int(kic in slbk), vet_fails=r.get('fails', ''),
                             vet_warn=r.get('warn', '')))
    rows.sort(key=lambda x: -x['snr'])
    with open(out_p, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()) if rows else ['kic'])
        w.writeheader(); w.writerows(rows)
    print(f'{len(seen)} detections, {len(rows)} lensing-consistent kept on {len({r["kic"] for r in rows})} stars')
    for k, v in sorted(drop.items(), key=lambda kv: -kv[1]):
        print(f'  dropped {v}: {k}')


if __name__ == '__main__':
    main(sys.argv)
