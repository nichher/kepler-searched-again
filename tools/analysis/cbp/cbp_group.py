"""Rank circumbinary-transit candidates from cbp_search.py events.

1. Clean events: drop those < 0.3 d from a data gap, deeper than 5 %, or with < 75 % of the box covered.
2. Global threshold from the flipped control: the SNR above which flipped events occur at FA_RATE per star.
3. Per star: dips above the threshold; 'consistent pairs' = pairs whose depths agree within x2 and
   durations within x3 (CBP transits on one star change duration from one conjunction to the next).
4. Flags: dips within 0.03 in phase of the star's eclipses (phase 0 and the strongest secondary phase are
   not known here, so only phase 0 +- 0.03 is flagged) and dips within 0.25 d of another star's dip
   (shared systematics).
Usage: cbp_group.py EVENTS.csv KNOWN.txt OUT_PREFIX [FA_RATE] [all_known_signals.csv]
Writes OUT_PREFIX_thresholds.txt, OUT_PREFIX_thr.json (duration-binned thresholds) and OUT_PREFIX_stars.csv; prints a summary."""
import csv, sys, collections, numpy as np

ev_f, known_f, outp = sys.argv[1:4]
FA = float(sys.argv[4]) if len(sys.argv) > 4 else 0.02
known = {l.split()[0]: l.split()[1] for l in open(known_f) if l.strip() and not l.startswith('#')}
ev = [e for e in csv.DictReader(open(ev_f)) if e['kind'] in ('dip', 'flip')]
nstar = len({e['kic'] for e in ev}) or 1
def clean(e):
    # n_detrend >= 2: the event must survive at least two detrendings; in_pad: boxes overlapping a padded
    # eclipse window are dropped (eclipse-removal residuals). Old event files without these columns pass.
    return (float(e['gap_dist_d']) >= 0.3 and abs(float(e['depth_ppm'])) <= 5e4 and float(e['cover']) >= 0.75
            and int(float(e.get('n_detrend') or 2)) >= 2 and not int(float(e.get('in_pad') or 0)))
ev = [e for e in ev if clean(e)]
# known ephemerides (KOIs, TCEs, Kirk 2016 EBs): a dip within max(duration, 0.3 d) of a predicted
# transit of any known signal on the same star is labelled 'known' and kept out of the candidate list
KS = collections.defaultdict(list)
if len(sys.argv) > 5:
    for r in csv.DictReader(open(sys.argv[5])):
        try:
            P, ep, du = float(r['period_d']), float(r['epoch_bkjd']), float(r['duration_h'] or 0)
        except ValueError:
            continue
        if P > 0:
            KS[r['kic']].append((P, ep, max(du / 24.0, 0.3), r['label']))
def known_match(kic, t):
    for P, ep, hw, lab in KS.get(kic, ()):
        x = (t - ep) / P
        if abs(x - round(x)) * P <= hw:
            return lab
    return ''
# control stars only (known CBP hosts excluded) for the threshold
fl = np.sort([float(e['snr']) for e in ev if e['kind'] == 'flip' and e['kic'] not in known])[::-1]
dp = np.sort([float(e['snr']) for e in ev if e['kind'] == 'dip' and e['kic'] not in known])[::-1]
import os
_st = ev_f.replace('.csv', '_status.txt')
if os.path.exists(_st):   # every searched star counts, including those with no events
    nctl = sum(1 for l in open(_st) if l.split()[0] not in known and ' ok ' in l + ' ')
else:
    nctl = len({e['kic'] for e in ev if e['kic'] not in known}) or 1
k = max(1, int(round(FA * nctl)))
thr = float(fl[k - 1]) if fl.size >= k else 7.0
thr = max(thr, 7.0)
with open(f'{outp}_thresholds.txt', 'w') as fo:
    for s in (6, 7, 8, 10, 12, 15, 20):
        line = f'SNR>={s:>3}: dips {int((dp >= s).sum()):5d}  flipped {int((fl >= s).sum()):5d}  (control stars {nctl})'
        print(line); fo.write(line + '\n')
    fo.write(f'threshold (flipped rate {FA}/star): {thr:.2f}\n')
print(f'threshold at flipped rate {FA}/star: SNR {thr:.2f}')
# duration-aware thresholds: flipped events (flares already clipped in cbp_search) split by box duration;
# each bin's threshold is the flipped SNR at FA / NBIN per star, never below 7
BINS = [(0, 2.5), (2.5, 5), (5, 10), (10, 99)]
def dbin(d):
    return next(i for i, (lo, hi) in enumerate(BINS) if lo <= d < hi)
kb = max(1, int(round(FA * nctl / len(BINS))))
THRB = []
for lo, hi in BINS:
    x = np.sort([float(e['snr']) for e in ev if e['kind'] == 'flip' and e['kic'] not in known
                 and lo <= float(e['dur_h']) < hi])[::-1]
    THRB.append(max(float(x[kb - 1]) if x.size >= kb else 7.0, 7.0))
import json
json.dump(dict(bins=BINS, thr=THRB, fa=FA, nctl=nctl, k_per_bin=kb), open(f'{outp}_thr.json', 'w'))
print('thresholds by box duration (h):', ', '.join(f'{lo}-{hi}: {t:.2f}' for (lo, hi), t in zip(BINS, THRB)))
def above(e):
    return float(e['snr']) >= THRB[dbin(float(e['dur_h']))]
# shared-time flag across stars
alld = np.sort([float(e['t']) for e in ev if e['kind'] == 'dip'])
def shared(t):
    return int(np.searchsorted(alld, t + 0.25) - np.searchsorted(alld, t - 0.25)) - 1
by = collections.defaultdict(list)
nknown = 0
for e in ev:
    if e['kind'] == 'dip' and above(e):
        if known_match(e['kic'], float(e['t'])):
            nknown += 1
            continue
        by[e['kic']].append(e)
rows = []
for kic, L in by.items():
    L.sort(key=lambda e: float(e['t']))
    pairs = 0
    for i in range(len(L)):
        for j in range(i + 1, len(L)):
            a, b = L[i], L[j]
            dr = float(a['depth_ppm']) / max(float(b['depth_ppm']), 1)
            wr = float(a['dur_h']) / float(b['dur_h'])
            if 0.5 <= dr <= 2 and 1 / 3 <= wr <= 3:
                pairs += 1
    # strictly periodic dips (every spacing an integer multiple n of one period, within 0.05 d x n so a
    # small period error can accumulate) point to a
    # second eclipsing binary blended in the aperture, not a circumbinary planet
    periodic = ''
    ts = [float(e['t']) for e in L]
    if len(ts) >= 3:
        sp = np.diff(ts)
        p0 = sp.min()
        if p0 > 0.5 and all(abs(x / p0 - round(x / p0)) * p0 < 0.05 * max(1, round(x / p0)) for x in sp):
            periodic = f'{p0:.3f}'
    nsh = sum(1 for e in L if shared(float(e['t'])) > 0)
    nph0 = sum(1 for e in L if min(float(e['phase']), 1 - float(e['phase'])) < 0.03)
    rows.append(dict(kic=kic, known=known.get(kic, ''), n_dips=len(L), periodic=periodic, consistent_pairs=pairs,
                     max_snr=max(float(e['snr']) for e in L), n_shared=nsh, n_phase0=nph0,
                     events=';'.join(f"{float(e['t']):.2f}:{float(e['depth_ppm']):.0f}:{float(e['dur_h']):.1f}:{float(e['snr']):.1f}:{float(e['phase']):.3f}"
                                     for e in L)))
rows.sort(key=lambda r: (-(r['consistent_pairs'] > 0), -r['max_snr']))
with open(f'{outp}_stars.csv', 'w', newline='') as fo:
    w = csv.DictWriter(fo, fieldnames=list(rows[0].keys()) if rows else ['kic'])
    w.writeheader(); w.writerows(rows)
print(f'stars with >=1 dip above threshold: {len(rows)} (known CBP hosts among them: {sum(1 for r in rows if r["known"])})')
print(f'dips at known KOI/TCE/EB ephemerides removed: {nknown}')
print(f'stars with >=1 consistent pair: {sum(1 for r in rows if r["consistent_pairs"] > 0)}')
