import json, sys, time
import numpy as np
sys.path.insert(0, '/home/claude/kepler-tps-rewrite/tools/analysis')
import gp_depth as G
KIC = 11259686
f2 = json.load(open('/home/claude/work/k512/f2.json')); theta = np.array(f2['fit']['theta'])
files, _ = G.fetch(KIC, '/home/claude/work/k512/cache')
raw = G.load_pdcsap(files)
t, y, e = raw['t'], raw['y'], raw['err']
# --- 18.52 d ephemeris uncertainty: depth SNR scan over period and mid-baseline epoch ---
P0, E0, T = 18.52384015, 54980.599162, 1.5
lc, _ = G.apply_masks(raw, ['34.4359387,55025.538,5.82,2.0'])
nmid = round((0.5 * (t.min() + t.max()) - E0) / P0); Tm0 = E0 + nmid * P0
def snr(P, Tm):
    ep = Tm - nmid * P
    w = G.extract_windows(lc, G.transit_centres(t.min(), t.max(), P, ep), T)
    d, s = G.depth_at_hyper(w, theta); return d / s
t0 = time.time(); s0 = snr(P0, Tm0); print('snr0', s0, time.time() - t0, flush=True)
dPs = np.linspace(-0.0008, 0.0008, 33); dTs = np.linspace(-0.6, 0.6, 25) / 24
grid = np.array([[snr(P0 + dp, Tm0 + dT) for dT in dTs] for dp in dPs])
np.save('/home/claude/work/k512/season/ephgrid_fine.npy', grid)
chi = -(grid ** 2)   # delta chi2 of the depth fit relative to no transit
chi -= chi.min()
L = np.exp(-0.5 * chi); L /= L.sum()
mp = (L.sum(1) * dPs).sum(); sp = np.sqrt((L.sum(1) * (dPs - mp) ** 2).sum())
mt = (L.sum(0) * dTs).sum(); st = np.sqrt((L.sum(0) * (dTs - mt) ** 2).sum())
cov = (L * np.outer(dPs - mp, dTs - mt)).sum()
tnow = 61390.0   # 2027-01-01 MJD ~ 61406; use 2027 Jan-Jun
for label, tq in (('2027-01-01', 61406.0), ('2027-07-01', 61587.0)):
    k = (tq - Tm0) / P0
    sig = np.sqrt(st ** 2 + (k * sp) ** 2 + 2 * k * cov)
    print(label, 'epochs', round(k), 'sigma_h', round(float(sig * 24), 1))
print(json.dumps(dict(nmid=nmid, Tmid_mjd=Tm0 + mt, P=P0 + mp, sigP_d=sp, sigTmid_h=st * 24, snr_max=float(grid.max()))))
