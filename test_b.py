"""Self-test of B on made-up pages of stick letters (no scroll data)."""
import sys, os, numpy as np, b_lib as L, b_run as R
from scipy import ndimage as nd
def page(seed, sym=False, H=1000, Wd=3000):
    r = np.random.default_rng(seed); P = np.zeros((H, Wd), np.float32); names = list('ΑΟΙΤΗΜΥΩ') if sym else L.NAMES; w = None if sym else np.array([12,1,2,3,10,.5,5,1.5,9,4,3,3,7,.5,10,4,4,8,8,4,1,1,.3,4.]); w = None if sym else w / w.sum()
    B = {n: nd.zoom(L.draw(L.LET[n], 2.8, .9), 2, order=1) for n in names}
    for y in np.arange(120, H - 120, 6.3 / .0768):
        x = 100
        while x < Wd - 100: b = B[r.choice(names, p=w)]; yy, xx = int(y + r.normal() * 2), int(x + r.normal() * 2); P[yy - 28:yy + 28, xx - 28:xx + 28] = np.maximum(P[yy - 28:yy + 28, xx - 28:xx + 28], b * (r.random() < .92)); x += 38 + r.normal() * 2
    return P, np.ones((H, Wd), bool)
if __name__ == '__main__':
    import json; os.makedirs(sys.argv[1], exist_ok=True); R.NMAX = int(sys.argv[2]); R.SOFT_ROUNDS = 3; R.NRM = 4; R.NSCR = R.NGAP = 1; L.ROUNDS = 8; L.cluster.__defaults__ = (8, 4096)
    st = sys.argv[3]; R.main([page(i, sys.argv[4] == 'sym') for i in range(4)], st, sys.argv[1]); r = json.load(open(f'{sys.argv[1]}/B_{st}.json')); print({k: r[k] for k in ('SCR', 'GAP', 'MIR', 'checks', 'ROWS_rival', 'line_period_mm', 'windows')}); print(r['text']['sigma_H'], r['text']['recognised_all24'])
