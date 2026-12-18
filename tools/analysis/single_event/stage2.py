"""Stage 2: shape test of single events on light curves. For each (kic, t) fits, within +-3 d of t, a line (the
null, fitted to all points), and four six-parameter event models on a line: a Paczynski microlensing curve, a
fast-rise exponential-decay (flare-like) curve, an asymmetric Gaussian and a trapezoid (flat-topped / boxy).
An event is credible only if the Paczynski curve (a) beats the line by BIC (the Paczynski model has four more
parameters: delta-chi2 - 4 ln n > DBIC_MIN) and (b) fits better than every alternative shape by MARGIN in chi2
(the alternatives have the same number of parameters, so chi2 differences compare them fairly). sign=-1 runs the flipped-curve control (the light curve is
negated, so dips are tested as if they were brightenings). Usage: stage2.py LIST.csv LCDIR SIGN OUT.csv"""
import csv, sys, os, math, numpy as np, warnings
from scipy.optimize import curve_fit
sys.path.insert(0, os.environ.get('WEIRD_CODE', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')))
from weird_features import clean, sap_ratio, near_gap, noise
warnings.filterwarnings('ignore')
def pac(t, b0, b1, fs, t0, tE, u0):
    u = np.sqrt(u0 ** 2 + ((t - t0) / tE) ** 2)
    return b0 + b1 * (t - t0) + fs * ((u ** 2 + 2) / (u * np.sqrt(u ** 2 + 4)) - 1)
def fred(t, b0, b1, a, t0, tr, td):
    x = t - t0
    return b0 + b1 * x + a * np.where(x < 0, np.exp(-0.5 * (x / tr) ** 2), np.exp(-x / td))
def agau(t, b0, b1, a, t0, sl, sr):
    x = t - t0
    return b0 + b1 * x + a * np.exp(-0.5 * (x / np.where(x < 0, sl, sr)) ** 2)
def trap(t, b0, b1, a, t0, w, g):
    """Flat top of half-width w with linear ramps of length g on both sides."""
    x = np.abs(t - t0)
    return b0 + b1 * (t - t0) + a * np.clip((w + g - x) / g, 0.0, 1.0)
DBIC_MIN = 100.0   # Paczynski vs line, BIC difference
MARGIN = float(os.environ.get('SE_MARGIN', 4.0))   # Paczynski must beat each alternative shape by this much chi2
def test(z, tt, sign):
    t, f, q, qu = clean(z)
    f = sign * f
    m = np.abs(t - tt) < 3.0
    if m.sum() < 100: return None
    x, y = t[m], f[m]
    s = noise(f[np.abs(t - tt) < 15]) or noise(y)
    side = np.abs(x - tt) > 1.0
    lin = np.polyfit(x[side] - tt, y[side], 1) if side.sum() > 20 else np.polyfit(x - tt, y, 1)
    r0 = y - np.polyval(lin, x - tt)
    pk = x[np.argmax(np.convolve(r0, np.ones(3) / 3, 'same'))]; amp = max(r0.max(), 3 * s)
    # null model: the line refitted to ALL points (its own best fit), not the line fitted outside the event
    chi_lin = np.sum((y - np.polyval(np.polyfit(x - tt, y, 1), x - tt)) ** 2) / s ** 2
    out = dict(n=int(m.sum()), noise=s, amp_sig=amp / s, chi_lin=chi_lin)
    fits = {}
    for nm, fn, p0, lo, hi in (
        ('pac', pac, [lin[1], lin[0], amp / 2, pk, 0.2, 0.5], [-1, -1, 0, pk - 0.5, 0.01, 1e-3], [1, 1, 10, pk + 0.5, 5, 3]),
        ('fred', fred, [lin[1], lin[0], amp, pk, 0.02, 0.1], [-1, -1, 0, pk - 0.5, 0.003, 0.005], [1, 1, 10, pk + 0.5, 3, 5]),
        ('agau', agau, [lin[1], lin[0], amp, pk, 0.1, 0.1], [-1, -1, 0, pk - 0.5, 0.005, 0.005], [1, 1, 10, pk + 0.5, 3, 3]),
        ('trap', trap, [lin[1], lin[0], amp, pk, 0.1, 0.05], [-1, -1, 0, pk - 0.5, 0.005, 0.005], [1, 1, 10, pk + 0.5, 3, 3])):
        best = None
        starts = ([(te, u) for te in (0.05, 0.2, 0.8) for u in (0.1, 0.4, 1.0)] if nm == 'pac'
                  else [(p0[4] * sc, p0[5] * sc) for sc in (1.0, 0.3, 3.0)])
        for a4, a5 in starts:
            p = list(p0); p[4], p[5] = a4, a5
            if nm == 'pac':   # start the blend flux so the start's peak matches the observed peak
                Am = (a5 ** 2 + 2) / (a5 * np.sqrt(a5 ** 2 + 4)); p[2] = min(amp / (Am - 1), 9.0)
            p = [min(max(v, l + 1e-9), h - 1e-9) for v, l, h in zip(p, lo, hi)]
            try:
                po, _ = curve_fit(fn, x, y, p0=p, bounds=(lo, hi), maxfev=4000)
                c = np.sum((y - fn(x, *po)) ** 2) / s ** 2
                if best is None or c < best[1]: best = (po, c)
            except Exception:
                pass
        fits[nm] = best
    if any(fits[k] is None for k in ('pac', 'fred', 'agau', 'trap')): return out
    out.update(chi_pac=fits['pac'][1], chi_fred=fits['fred'][1], chi_agau=fits['agau'][1], chi_trap=fits['trap'][1],
               t0=fits['pac'][0][3], tE=fits['pac'][0][4], u0=fits['pac'][0][5], fs=fits['pac'][0][2],
               rise_decay=fits['agau'][0][4] / fits['agau'][0][5], dof=int(m.sum()) - 6)
    out['dchi_det'] = chi_lin - out['chi_pac']
    out['dbic_det'] = out['dchi_det'] - 4 * math.log(int(m.sum()))   # line (2 parameters) vs Paczynski (6)
    out['dchi_pf'] = out['chi_fred'] - out['chi_pac']           # > 0: Paczynski fits better than a flare
    out['dchi_pg'] = out['chi_agau'] - out['chi_pac']           # ... than an asymmetric Gaussian
    out['dchi_pt'] = out['chi_trap'] - out['chi_pac']           # ... than a trapezoid (boxy, flat-topped)
    out['dchi_alt'] = min(out['dchi_pf'], out['dchi_pg'], out['dchi_pt'])
    out['rchi_pac'] = out['chi_pac'] / out['dof']
    zz = dict(z); 
    if sign < 0:
        zz = {k: z[k] for k in z.files}; zz['pdc'] = 2 * np.nanmedian(z['pdc']) - z['pdc']; zz['sap'] = 2 * np.nanmedian(z['sap']) - z['sap']
    out['sap'] = sap_ratio(zz, out['t0'], +1)
    out['gap'] = near_gap(t, (out['t0'],))
    return out
def credible(o):
    # good fit: reduced chi2 < 3, or (high SNR) the Paczynski model leaves < 3% of the event's chi2 unexplained
    return (o.get('dbic_det', 0) > DBIC_MIN and o['dchi_alt'] > MARGIN and 0.5 <= o['rise_decay'] <= 2.0
            and (o['rchi_pac'] < 3.0 or o['chi_pac'] - o['dof'] < 0.03 * o['dchi_det']) and np.isfinite(o['sap']) and 0.5 <= o['sap'] <= 2.0 and not o['gap'])
if __name__ == '__main__':
    lst, lcdir, sign, outf = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
    rows = []
    for r in csv.DictReader(open(lst)):
        p = os.path.join(lcdir, f"{r['kic']}.npz")
        if not os.path.exists(p): continue
        z = np.load(p)
        o = test(z, float(r['t']), sign)
        if o is None: continue
        o = {k: (round(float(v), 4) if isinstance(v, (float, np.floating)) else v) for k, v in o.items()}
        o['kic'] = r['kic']; o['t_in'] = r['t']; o['credible'] = bool('dbic_det' in o and credible(o))
        rows.append(o)
    keys = sorted({k for o in rows for k in o})
    with open(outf, 'w', newline='') as fo:
        w = csv.DictWriter(fo, fieldnames=keys); w.writeheader(); w.writerows(rows)
    print(len(rows), 'tested', sum(o['credible'] for o in rows), 'credible', file=sys.stderr)
