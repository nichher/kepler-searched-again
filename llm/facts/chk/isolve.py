"""Joint empirical correction of the iodine atlas from all epochs of all stars (same idea as tsolve, in the observatory frame).
q = r / M_T / depth, with M_T the model evaluated with no iodine (p[IOD]=0), stacked on a global wavelength grid."""
import numpy as np
from iodc import core, pipeline


def correction(atlas, sets, d=0.006, clip=5.0, vmax=1500.0):
    """sets: list of (template, R). Returns the new atlas flux and the rms of the stacked correction."""
    model = core.Model(*atlas, tuple(pipeline.DEFAULT['lsf'])); aw, af = atlas
    G = np.arange(4950.0, 6450.0, d); N = sum(len(R) for _, R in sets)
    A = np.full((N, len(G)), np.nan, np.float32); W = np.zeros((N, len(G)), np.float32); n = -1
    for tem, R in sets:
        npx = R[0]['flux'].shape[1]; pix = np.arange(-(npx // 2), npx - npx // 2).astype(float)
        V = np.array([r['vel'] - r['dv'] for r in R]); rvn = np.nanmedian(V, 1); off = np.nanmedian(V - rvn[:, None], 0)
        for i, r in enumerate(R):
            n += 1; p = r['p']
            ok = np.isfinite(p[:, 0]) & (np.abs(V[i] - rvn[i] - off) < vmax) & (np.abs(p[:, core.IOD] - 1) < .3) & (np.abs(p[:, core.TEM] - 1) < .4)
            g = np.flatnonzero(ok); q = p[g].copy(); fl = r['flux'][g].astype(float)
            cs = core.ChunkSet(model, fl, None, tem.wave[g], tem.flux[g]); cs._freeze(p[g]); q[:, core.IOD] = 0.0; MT = cs.eval(q)[0]
            idp = np.clip(p[g, core.IOD], .7, 1.3)[:, None]
            with np.errstate(all='ignore'):
                Q = (fl - r['model'][g]) / MT / idp; Wt = np.where((r['sw'][g] > 0) & np.isfinite(Q) & (MT > 0), MT ** 2 / np.clip(fl, 1, None), 0)
            lam = p[g, core.W0, None] + pix * (p[g, core.W1, None] + pix * p[g, core.W2, None])
            for k in range(len(g)):
                if not Wt[k].any(): continue
                i0, i1 = np.searchsorted(G, [lam[k, 0], lam[k, -1]]); gg = G[i0:i1]
                a = np.interp(gg, lam[k], np.nan_to_num(Q[k])); w = np.interp(gg, lam[k], Wt[k])
                new = w > W[n, i0:i1]; A[n, i0:i1][new] = a[new]; W[n, i0:i1][new] = w[new]
    import warnings
    with warnings.catch_warnings(), np.errstate(all='ignore'):
        warnings.simplefilter('ignore'); m = np.zeros(len(G)); cnt = np.zeros(len(G))
        for s in range(0, len(G), 20000):
            a, w = A[:, s:s + 20000], W[:, s:s + 20000].copy(); am = np.where(w > 0, a, np.nan)
            med = np.nanmedian(am, 0); mad = 1.4826 * np.nanmedian(np.abs(am - med), 0); w[~(np.abs(a - med) <= clip * np.maximum(mad, 1e-4))] = 0
            sw = w.sum(0); m[s:s + 20000] = np.where(sw > 0, (w * np.nan_to_num(a)).sum(0) / np.maximum(sw, 1e-30), 0); cnt[s:s + 20000] = (w > 0).sum(0)
    m[cnt < 0.3 * N] = 0
    return af + np.interp(aw, G, m, left=0, right=0), float(np.sqrt(np.mean(m[cnt >= 0.3 * N] ** 2)))
