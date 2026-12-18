"""Group individually weak circumbinary-transit dips by expected timing (a simple QATS-like search).

Input: cbp_search.py events (v2, with n_detrend), the sample CSV (binary periods) and optionally the
all_known_signals.csv ephemerides. For every star and sign (dips, and the flipped control):
  * keep clean events (cbp_select.clean_event, the same selector as cbp_group's candidates): >= 0.3 d from
    a gap, |depth| <= 5 %, box coverage >= 75 %, found by >= 2 of the detrendings, not overlapping a padded
    eclipse window (in_pad), not at a known KOI/TCE/EB ephemeris, and not in a binary-phase cluster (>= 3 events within
    0.02 in phase: leftover eclipses);
  * for trial planet periods Pp on a log grid from max(3 P_bin, 20 d) to 1500 d, and each event as anchor,
    predict anchor + k Pp; at each prediction take the strongest event within the timing window
    W = max(0.5 d, min(0.25 P_bin, 3 d)) whose depth is within x2.5 of the anchor's;
  * score S = sqrt(sum SNR^2) over the picked events (>= 2 events), keep the best (Pp, anchor).
The flipped control gives the S threshold (rate FA per star) and the single-event threshold.
Usage: cbp_qats.py EVENTS.csv SAMPLE.csv KNOWN_CBP.txt OUT_PREFIX [FA] [all_known_signals.csv]
Writes OUT_PREFIX_strings.csv (best string per star and sign) and OUT_PREFIX_summary.txt."""
import csv, sys, os, collections, numpy as np
import importlib.util as _ilu, os as _os
_sp = _ilu.spec_from_file_location('cbp_select', _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), 'cbp_select.py'))
SEL = _ilu.module_from_spec(_sp); _sp.loader.exec_module(SEL)   # shared event selector (python -I: no sys.path entry)

ev_f, samp_f, known_f, outp = sys.argv[1:5]
FA = float(sys.argv[5]) if len(sys.argv) > 5 else 0.02
KSF = sys.argv[6] if len(sys.argv) > 6 else None
Pbin = {r['kic']: float(r['period']) for r in csv.DictReader(open(samp_f))}
known = {l.split()[0]: l.split()[1] for l in open(known_f) if l.strip() and not l.startswith('#')}
KS = collections.defaultdict(list)
if KSF:
    for r in csv.DictReader(open(KSF)):
        try:
            P, ep, du = float(r['period_d']), float(r['epoch_bkjd']), float(r['duration_h'] or 0)
        except ValueError:
            continue
        if P > 0:
            KS[r['kic']].append((P, ep, max(du / 24.0, 0.3)))


def at_known(kic, t):
    if kic in known:      # published CBP hosts: keep their (KOI-listed) transits for the recovery check
        return False
    for P, ep, hw in KS.get(kic, ()):
        x = (t - ep) / P
        if abs(x - round(x)) * P <= hw:
            return True
    return False


QATS_SNR_MIN = float(os.environ.get('CBP_QATS_SNR_MIN', 4.0))   # v3 string event floor (was 5; search floor 3.5:
# at 3.5 the extra events raise the flipped string threshold and Kepler-38 / -1661 strings fall below it, full5)
rows = [e for e in csv.DictReader(open(ev_f)) if e['kind'] in ('dip', 'flip') and SEL.clean_event(e)
        and float(e['snr']) >= QATS_SNR_MIN]
by = collections.defaultdict(list)
for e in rows:
    if not at_known(e['kic'], float(e['t'])):
        by[(e['kic'], e['kind'])].append(e)
# phase clusters (leftover eclipses): drop events in any 0.04-wide phase bin holding >= 3 events
for key, L in by.items():
    ph = np.array([float(e['phase']) for e in L])
    keep = []
    for e, p in zip(L, ph):
        d = np.abs(((ph - p) + 0.5) % 1.0 - 0.5)
        if (d < 0.02).sum() < 3:
            keep.append(e)
    by[key] = keep


def best_string(L, P):
    if len(L) < 2:
        return None
    t = np.array([float(e['t']) for e in L]); s = np.array([float(e['snr']) for e in L])
    d = np.array([float(e['depth_ppm']) for e in L])
    o = np.argsort(t); t, s, d = t[o], s[o], d[o]
    W = max(0.5, min(0.25 * P, 3.0))
    pmin = max(3 * P, 20.0)
    if pmin >= 1500:
        return None
    grid = np.exp(np.arange(np.log(pmin), np.log(1500.0), 0.004))
    best = None
    span0, span1 = t[0] - 1, t[-1] + 1
    for Pp in grid:
        for i in range(t.size):
            ks = np.arange(np.ceil((span0 - t[i]) / Pp), np.floor((span1 - t[i]) / Pp) + 1)
            pred = t[i] + ks * Pp
            lo = np.searchsorted(t, pred - W); hi = np.searchsorted(t, pred + W)
            tot, used = 0.0, []
            for a, b in zip(lo, hi):
                if b <= a:
                    continue
                cand = [j for j in range(a, b) if 0.4 <= d[j] / d[i] <= 2.5]
                if not cand:
                    continue
                j = max(cand, key=lambda j: s[j])
                tot += s[j] ** 2; used.append(j)
            if len(used) >= 2:
                S = float(np.sqrt(tot))
                if best is None or S > best[0]:
                    best = (S, float(Pp), [round(float(t[j]), 3) for j in used], [round(float(s[j]), 1) for j in used],
                            [int(d[j]) for j in used])
    return best


out = []
for (kic, kind), L in by.items():
    b = best_string(L, Pbin.get(kic, 10.0))
    smax = max(float(e['snr']) for e in L) if L else 0
    out.append(dict(kic=kic, kind=kind, known=known.get(kic, ''), n_events=len(L), max_single=round(smax, 2),
                    S=round(b[0], 2) if b else 0, Pp=round(b[1], 2) if b else '', n_used=len(b[2]) if b else 0,
                    times=';'.join(map(str, b[2])) if b else '', snrs=';'.join(map(str, b[3])) if b else '',
                    depths=';'.join(map(str, b[4])) if b else ''))
st = ev_f.replace('.csv', '_status.txt')
nctl = sum(1 for l in open(st) if ' ok ' in l + ' ' and l.split()[0] not in known) if os.path.exists(st) else \
    len({r['kic'] for r in out if not r['known']})
k = max(1, int(round(FA * nctl)))
fS = sorted([r['S'] for r in out if r['kind'] == 'flip' and not r['known']], reverse=True)
f1 = sorted([r['max_single'] for r in out if r['kind'] == 'flip' and not r['known']], reverse=True)
thrS = max(fS[k - 1] if len(fS) >= k else 0, 10.0)
thr1 = max(f1[k - 1] if len(f1) >= k else 0, 7.0)
with open(f'{outp}_strings.csv', 'w', newline='') as fo:
    w = csv.DictWriter(fo, fieldnames=['kic', 'kind', 'known', 'n_events', 'max_single', 'S', 'Pp', 'n_used', 'times', 'snrs', 'depths']); w.writeheader()
    w.writerows(sorted(out, key=lambda r: (r['kind'], -r['S'])))
lines = [f'control stars {nctl}; FA {FA}/star -> k={k}',
         f'single-event threshold (flipped): {thr1:.2f}', f'string threshold S (flipped): {thrS:.2f}']
for x in (10, 12, 15, 20, 30):
    lines.append(f'S>={x}: dip strings {sum(1 for r in out if r["kind"]=="dip" and not r["known"] and r["S"]>=x)}'
                 f'  flipped {sum(1 for r in out if r["kind"]=="flip" and not r["known"] and r["S"]>=x)}')
for r in sorted(out, key=lambda r: r['kic']):
    if r['known'] and r['kind'] == 'dip':
        lines.append(f"{r['known']}: S={r['S']} Pp={r['Pp']} n={r['n_used']} max_single={r['max_single']} "
                     f"{'STRING' if r['S'] >= thrS else ''}{' SINGLE' if r['max_single'] >= thr1 else ''}")
open(f'{outp}_summary.txt', 'w').write('\n'.join(lines) + '\n')
print('\n'.join(lines))
