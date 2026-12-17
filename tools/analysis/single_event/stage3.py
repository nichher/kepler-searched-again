"""Usage: stage3.py S2_BRT.csv LCDIR_BRT S2_DIP.csv LCDIR_DIP
Stage 3: the event must stand out from the star's own variability: peak amplitude (stage-2 amp_sig x noise)
> 2 x the 5-95% range of the rest of the quarter (cleaned PDC, excluding +-2 d around the event)."""
import csv, sys, numpy as np
import os
sys.path.insert(0, os.environ.get('WEIRD_CODE', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))); from weird_features import clean
def rise_time(z, t0, sign=1):
    """Days from the first cadence above half the peak (on the rising side) to the peak, within +-1 d.
    Flares at 30-min cadence rise in 1-2 cadences; a microlensing or self-lensing event rises symmetrically."""
    t, f, q, qu = clean(z); f = sign * f
    m = np.abs(t - t0) < 1.0
    if m.sum() < 20: return np.nan
    x, y = t[m], f[m]; side = np.abs(x - t0) > 0.6
    y = y - (np.median(y[side]) if side.sum() > 5 else np.median(y))
    ys = np.convolve(y, np.ones(3) / 3, 'same'); ip = int(np.argmax(ys)); half = ys[ip] / 2
    j = ip
    while j > 0 and ys[j - 1] > half: j -= 1
    return float(x[ip] - x[j])

def qrange(z, t0, sign=1):
    t, f, q, qu = clean(z); f = sign * f
    m = np.abs(t - t0) > 2
    if m.sum() < 200: return np.nan
    p5, p95 = np.percentile(f[m], [5, 95]); return p95 - p5
if __name__ == '__main__':
    for nm, f2, d, sign in (('brt', sys.argv[1], sys.argv[2], 1), ('dip', sys.argv[3], sys.argv[4], -1)):
        r = [x for x in csv.DictReader(open(f2)) if x['credible'] == 'True']
        keep = []
        for x in r:
            z = np.load(f"{d}/{x['kic']}.npz"); rg = qrange(z, float(x['t0']), sign)
            amp = float(x['amp_sig']) * float(x['noise'])
            if np.isfinite(rg) and amp > 2 * rg:
                rt = rise_time(z, float(x['t0']), sign)
                keep.append((x['kic'], x['t0'], round(amp / rg, 2), x['amp_sig'], x['tE'], x['u0'], x['dchi_pf'], round(rt, 3), 'PASS' if rt >= 0.1 else 'flare-like'))
        print(nm, len(r), '-> contrast', len(keep), '-> rise >= 0.1 d', sum(k[-1] == 'PASS' for k in keep))
        for k in keep: print('  ', *k)
