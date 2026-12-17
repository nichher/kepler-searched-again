"""Strong-event coincidence: at 200k stars the shared-day test's background (~88 weak events per 0.5 d) hides
rare large spacecraft events. Count, per 0.5-d bin (and the bin either side), how many distinct stars have an
event stronger than S noise units; a star's event is 'strong-shared' if >= M other stars have a strong event
within +-0.3 d. Writes ranked_v2.csv with a new label glitch?_strongshared and a strong_nb column."""
import csv, sys, numpy as np
from scipy.stats import poisson
S, M = float(sys.argv[1]) if len(sys.argv) > 1 else 30, int(sys.argv[2]) if len(sys.argv) > 2 else 2
R = list(csv.DictReader(open('ranked_full.csv')))
ev = []
for i, r in enumerate(R):
    for nm in ('dip_top', 'brt_top'):
        for tok in (r[nm] or '').split(';'):
            if tok:
                t, d, dur, rb = (float(x) for x in tok.split(':'))
                if not (r['koi'] or r['has_tce'] == '1' or float(r['per_frac'] or 0) >= 0.5):
                    ev.append((t, d, i))   # pool: aperiodic, not-known stars only (EB eclipses swamp the rate)
ev = np.array(ev); strong = ev[ev[:, 1] >= S]; strong = strong[np.argsort(strong[:, 0])]
ts, own = strong[:, 0], strong[:, 2].astype(int)
out = []
for i, r in enumerate(R):
    best = 0
    for nm in ('dip_top', 'brt_top'):
        for k, tok in enumerate((r[nm] or '').split(';')):
            if tok and k < 3:
                t, d, dur, rb = (float(x) for x in tok.split(':'))
                if d < S: continue
                lo, hi = np.searchsorted(ts, t - 0.3), np.searchsorted(ts, t + 0.3)
                near = len(set(own[lo:hi].tolist()) - {i})
                a, b = np.searchsorted(ts, t - 15), np.searchsorted(ts, t + 15)
                c1, c2 = np.searchsorted(ts, t - 1), np.searchsorted(ts, t + 1)
                nbg = len(set(own[a:c1].tolist()) | set(own[c2:b].tolist()))   # stars with strong events in 28 d
                lam = max(nbg * 0.6 / 28.0, 0.05)
                if near >= M and poisson.sf(near - 1, lam) < 1e-4:
                    best = max(best, near)
    r['strong_nb'] = best
    if best >= M and not r['category'].startswith(('glitch', 'answer')):
        r['category'] = 'glitch?_strongshared'
    elif best >= M and r['category'].startswith('glitch') and 'strongshared' not in r['category']:
        r['category'] += '_strongshared'
    out.append(r)
w = csv.DictWriter(open('ranked_v2.csv', 'w', newline=''), fieldnames=list(out[0].keys())); w.writeheader(); w.writerows(out)
import collections
for N in (300, 1000, 3000):
    c = collections.Counter('glitch' if r['category'].startswith('glitch') else r['category'] for r in out[:N]); print(N, dict(c))
print('strong-shared newly flagged in top 3000:', sum(r['category'] == 'glitch?_strongshared' for r in out[:3000]))
