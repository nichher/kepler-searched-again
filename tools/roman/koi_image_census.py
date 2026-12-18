"""Image-level companion census of KOI hosts (0.3-4") from blend_image.py outputs, compared with the catalogue-level census of the same hosts.

usage: koi_image_census.py IMGDIR KOI_TABLE.csv KOI_CENSUS.csv OUT_PREFIX [CENSUS_COMPANIONS.csv]
  IMGDIR       blend_image.py output for the sampled hosts (<kepid>__<exposure>.json)
  KOI_TABLE    cumulative KOI table (kepid, koi_disposition, koi_depth, koi_kepmag, ...)
  KOI_CENSUS   OUT_PREFIX_koi.csv of koi_census.py (catalogue-level n_comp per KOI) - used for the same-host comparison
Host classes: 'clean' = >=2 usable exposures, >=30 PSF stars, no saturated core pixels (companions measurable from the 0.5" inner working
angle outwards); 'sat' = saturated primary (the core and its bleed trail are masked, so only separations beyond the innermost unmasked
annulus of the contrast curve are searched; the primary magnitude is taken as Kp + the median (F146 - Kp) of the clean hosts).
A companion is kept when it is found in >= 2 exposures within 0.2", is not in the 1.2-1.7" PSF-ring zone at dF146 > 6 and not a fixed-PA
residual (1.2-1.6", dF146 6-8, PA within 4 deg of the known residual PAs). Blend test per KOI: d*(1+10^(0.4 dKp)) <= 1, dKp = dF146 (+0,+1,+2).
Prints counts with Wilson 68% intervals; writes OUT_PREFIX_hosts.csv and OUT_PREFIX_koi.csv.
"""
import sys, glob, json, math
import numpy as np, pandas as pd
img, koif, catf, out = sys.argv[1:5]
SPIKE = [11, 25, 51, 95, 117, 130, 165, 190, 214, 230, 262, 287, 312, 357]
koi = pd.read_csv(koif, dtype={'kepid': str}); cat = pd.read_csv(catf, dtype={'kepid': str})
kp = koi.groupby('kepid').koi_kepmag.first()
R = {}
for f in glob.glob(f'{img}/*__*.json'):
    d = json.load(open(f))
    if d.get('status') == 'ok':
        R.setdefault(d['id'], []).append(d)

def wilson(k, n, z=1.0):
    if n == 0: return (float('nan'),) * 2
    p = k / n; den = 1 + z * z / n; c = (p + z * z / (2 * n)) / den; h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return c - h, c + h

rows = []
for k, ok in R.items():
    best = [r for r in ok if r['n_psf_stars'] >= 30]
    cls = 'clean' if (len(best) >= 2 and max(r['n_saturated_core'] for r in best) == 0) else 'sat' if len(ok) >= 2 else 'one'
    rows.append(dict(kepid=k, n_exp=len(ok), cls=cls, pm=float(np.median([r['primary_mag'] for r in ok])), kp=kp.get(k, np.nan),
                     inner=max(min((c[0] for c in r['contrast']), default=9.0) for r in ok)))
H = pd.DataFrame(rows).set_index('kepid')
off = float((H[H.cls == 'clean'].pm - H[H.cls == 'clean'].kp).median())
print(f'hosts with >=1 usable exposure: {len(H)}; clean {int((H.cls=="clean").sum())}, saturated {int((H.cls=="sat").sum())}, single exposure {int((H.cls=="one").sum())}; median F146-Kp (clean) {off:.2f}')
comp = []
for k, ok in R.items():
    if H.cls[k] == 'one': continue
    pm = H.pm[k] if H.cls[k] == 'clean' else H.kp[k] + off
    for r in ok:
        ring = [c for c in r['companions'] if 1.25 <= c['sep'] <= 1.65]
        for c in r['companions']: c['ring'] = len(ring) >= 3
    used = set()
    for i, r in enumerate(ok):
        for j, c in enumerate(r['companions']):
            if (i, j) in used: continue
            grp = [c]
            for i2 in range(i + 1, len(ok)):
                for j2, c2 in enumerate(ok[i2]['companions']):
                    if (i2, j2) not in used and math.hypot(c['dE'] - c2['dE'], c['dN'] - c2['dN']) < 0.2:
                        used.add((i2, j2)); grp.append(c2); break
            if len(grp) < 2 or c['sep'] < H.inner[k] or c['sep'] > 4.0: continue
            m = float(np.median([g['mag'] for g in grp])); dF = m - pm
            pa = grp[0]['pa']; sep = float(np.mean([g['sep'] for g in grp]))
            art = (1.2 <= sep <= 1.7 and dF > 6.0 and (any(g['ring'] for g in grp) or min(abs((pa - a + 180) % 360 - 180) for a in SPIKE) < 4))
            art = art or (H.cls[k] == 'sat' and 1.2 <= sep <= 1.7 and dF > 4.0)     # PSF-ring knots of saturated hosts reach dF146 ~ 4-6 as well
            if art or dF < -0.5: continue
            comp.append(dict(kepid=k, sep=round(sep, 3), pa=pa, dF146=round(dF, 2), snr=max(g['snr'] for g in grp), cls=H.cls[k]))
C = pd.DataFrame(comp)
H['n_comp_img'] = C.groupby('kepid').size().reindex(H.index).fillna(0).astype(int) if len(C) else 0
H['n_comp_img2'] = C[C.sep < 2.0].groupby('kepid').size().reindex(H.index).fillna(0).astype(int) if len(C) else 0
H['n_comp_img1'] = C[C.sep < 1.0].groupby('kepid').size().reindex(H.index).fillna(0).astype(int) if len(C) else 0
zone = lambda lo, hi: C[(C.sep >= lo) & (C.sep < hi)].groupby('kepid').size().reindex(H.index).fillna(0).astype(int) if len(C) else 0
H['n_in'] = zone(0.0, 1.2); H['n_mid'] = zone(1.7, 4.01)                  # 1.2-1.7" is the PSF-ring zone of saturated hosts: not searched
H['min_dF'] = C.groupby('kepid').dF146.min().reindex(H.index) if len(C) else np.nan
H['n_comp_cat'] = cat.groupby('kepid').n_comp.first().reindex(H.index)
H.to_csv(out + '_hosts.csv'); C.to_csv(out + '_companions.csv', index=False)
K = koi[koi.kepid.isin(H.index[H.cls != 'one'])].copy()
K['cls'] = K.kepid.map(H.cls); K['n_img'] = K.kepid.map(H.n_comp_img); K['n_img2'] = K.kepid.map(H.n_comp_img2); K['n_cat'] = K.kepid.map(H.n_comp_cat)
K['min_dF'] = K.kepid.map(H.min_dF); d = K.koi_depth * 1e-6
for o, nm in ((0, 'host0'), (1, 'host1'), (2, 'host2')):
    K[nm] = d * (1.0 + 10 ** (0.4 * (K.min_dF + o))) <= 1.0
K.to_csv(out + '_koi.csv', index=False)
print('\nPer host (companions 0.3-4" after artefact rejection; image-level vs catalogue-level on the same hosts):')
for cl in ('clean', 'sat', 'all'):
    g = H if cl == 'all' else H[H.cls == cl]; g = g[g.cls != 'one']
    n = len(g)
    if not n: continue
    for lab, col in (('image 0.3-4"', 'n_comp_img'), ('image <2"', 'n_comp_img2'), ('image <1"', 'n_comp_img1'), ('catalogue 0.3-4"', 'n_comp_cat')):
        kk = int((g[col] > 0).sum()); lo, hi = wilson(kk, n)
        print(f'  {cl:6s} hosts n={n:4d}  {lab:17s}: {kk:3d} ({100*kk/n:.1f}%, 68% CI {100*lo:.1f}-{100*hi:.1f})')
cs = pd.read_csv(sys.argv[5], dtype={'kepid': str}) if len(sys.argv) > 5 else None
if cs is not None:
    cs = cs[cs.kepid.isin(H.index[H.cls != 'one'])]
    H['cat_in'] = cs[cs.sep < 1.2].groupby('kepid').size().reindex(H.index).fillna(0).astype(int); H['cat_mid'] = cs[cs.sep >= 1.7].groupby('kepid').size().reindex(H.index).fillna(0).astype(int)
    g = H[H.cls != 'one']; n = len(g)
    print(f'\nZones on the same {n} hosts (1.2-1.7" excluded):')
    for lab, a, b in (('0.3-1.2"', 'n_in', 'cat_in'), ('1.7-4"', 'n_mid', 'cat_mid')):
        ka, kb = int((g[a] > 0).sum()), int((g[b] > 0).sum()); la, ha = wilson(ka, n); lb, hb = wilson(kb, n)
        print(f'  {lab:9s} image {ka:3d} ({100*ka/n:.1f}%, 68% CI {100*la:.1f}-{100*ha:.1f})   catalogue {kb:3d} ({100*kb/n:.1f}%, {100*lb:.1f}-{100*hb:.1f})   image-only hosts {int(((g[a]>0)&(g[b]==0)).sum())}')
    g.to_csv(out + '_zones.csv')
print('\nPer KOI (hosts with >=2 exposures):')
for disp, g in list(K.groupby('koi_disposition')) + [('ALL', K)]:
    n = len(g)
    print(f'  {disp:15s} n={n:4d}  companion (image 0.3-4"): {int((g.n_img>0).sum()):3d} ({100*(g.n_img>0).mean():.1f}%)  <2": {int((g.n_img2>0).sum()):3d}  catalogue same KOIs: {int((g.n_cat>0).sum()):3d} ({100*(g.n_cat>0).mean():.1f}%)  can host dKp=dF: {int(g.host0.sum())}  +1: {int(g.host1.sum())}  +2: {int(g.host2.sum())}')
