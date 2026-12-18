"""Companion census of Kepler KOI hosts in the Roman 'Kepler mega tile' (program 1087, F146) L4 catalogs.

usage: koi_census.py KOI_SRC.csv KOI_TABLE.csv [GAIA.csv] OUT_PREFIX
  KOI_SRC.csv   from blend_fetch.py (id = kepid)
  KOI_TABLE.csv cumulative KOI table: kepid,kepoi_name,koi_disposition,koi_depth,koi_kepmag,koi_steff,...
  GAIA.csv      optional Gaia DR3 cone results: tid,source_id,ra,dec,phot_g_mean_mag,dist[,pmra,pmdec]; proper motions, when present, move Gaia positions to the Roman epoch
Method (catalog level; no image re-analysis):
  * primary = brightest F146 source within 1.0" of the KIC position, per exposure;
  * companions = sources 0.3-4.0" from the primary with S/N >= 7, seen in every exposure of the host
    (matched within 0.15"), at least 2 exposures required;
  * the primary's catalog flux is biased low when its core is saturated (most hosts in 28 s), so the
    primary F146 magnitude is predicted from Kp and Teff with a relation fitted on unsaturated hosts
    (psf_flags == 0 and not flagged); delta-F146 uses that prediction when the primary is flagged;
  * sources at 1.2-1.7" with dF146 > 6.5 are dropped: the F146 PSF residual of saturated stars shows
    knots there (seen as rings of equal-brightness "sources" around unrelated stars);
  * blend test per KOI: a companion can host the signal if depth * (1 + 10^(0.4 dKp)) <= 1; dKp is not
    measured, so we report three bounds: dKp = dF146 ("can_host_max", most favourable), dF146 + 1 ("can_host") and dF146 + 2
    ("can_host_red", late-M / reddened background companion).
Outputs OUT_PREFIX_companions.csv (per host-companion), OUT_PREFIX_koi.csv (per KOI) and prints aggregate counts.
"""
import sys, math
import numpy as np, pandas as pd
DT = 9.5                                                  # yr from Gaia DR3 (2016.0) to the Roman Kepler-tile epoch (~2025.5)

src = pd.read_csv(sys.argv[1], dtype={'id': str}); koi = pd.read_csv(sys.argv[2], dtype={'kepid': str})
gaia = pd.read_csv(sys.argv[3], dtype={'tid': str}) if len(sys.argv) > 4 else None   # [SRC KOI GAIA OUT] has 5 argv entries incl. the script
out = sys.argv[-1]
src = src[(src.prog == 1087) & (src.filt == 'f146') & np.isfinite(src.mag) & (src.psf_flux > 0)]
host = koi.groupby('kepid').agg(kepmag=('koi_kepmag', 'first'), teff=('koi_steff', 'first'), ra=('ra', 'first'), dec=('dec', 'first'))

prim, perexp = {}, {}
for (k, e), g in src.groupby(['id', 'exp']):
    c = g[g.sep_kic < 1.0]
    if not len(c):
        continue
    p = c.loc[c.mag.idxmin()]
    cd = math.cos(math.radians(p.dec))
    dE = (g.ra - p.ra) * cd * 3600; dN = (g.dec - p.dec) * 3600
    o = g.assign(dE=dE, dN=dN, sep=np.hypot(dE, dN), snr=g.psf_flux / g.psf_flux_err)
    o = o[(o.sep >= 0.3) & (o.sep <= 4.0) & (o.snr >= 7)]
    perexp.setdefault(k, []).append(o)
    prim.setdefault(k, []).append((p.mag, int(p.psf_flags), p.ra, p.dec))

# primary F146 from Kp, Teff (fit on unsaturated primaries)
rows = []
for k, v in prim.items():
    if k in host.index:
        rows.append((k, np.median([x[0] for x in v]), max(x[1] for x in v), host.kepmag[k], host.teff[k]))
P = pd.DataFrame(rows, columns=['kepid', 'mag', 'flag', 'kepmag', 'teff']).set_index('kepid')
fit = P[(P.flag == 0) & np.isfinite(P.teff) & np.isfinite(P.kepmag) & (P.kepmag > 16.0)]
x = (fit.teff - 5500) / 1000; y = fit.mag - fit.kepmag
for _ in range(3):                                         # clipped quadratic
    co = np.polyfit(x, y, 2); r = y - np.polyval(co, x); s = 1.4826 * np.median(np.abs(r - np.median(r))); m = np.abs(r) < 3 * s; x, y = x[m], y[m]
print(f'F146-Kp relation from {len(x)} unsaturated hosts: coeffs {np.round(co, 3)}, scatter {s:.2f} mag')
P['pred'] = P.kepmag + np.polyval(co, (P.teff.fillna(5500) - 5500) / 1000)
P['pmag'] = np.where(P.flag == 0, P.mag, P.pred)
print('hosts with a primary:', len(P), ' flagged (saturated) primaries:', int((P.flag != 0).sum()),
      ' median (catalog - predicted) for flagged:', round(float((P.mag - P.pred)[P.flag != 0].median()), 2))

comp = []
for k, lst in perexp.items():
    if k not in P.index or len(lst) < 2:
        continue
    a = lst[0]
    for _, c in a.iterrows():
        mags = [c.mag]; okc = True
        for b in lst[1:]:
            d = np.hypot(b.dE - c.dE, b.dN - c.dN)
            if len(d) and d.min() < 0.15:
                mags.append(b.mag[d.idxmin()])
            else:
                okc = False; break
        if not okc:
            continue
        dF = float(np.median(mags)) - P.pmag[k]
        if 1.2 <= c.sep <= 1.7 and dF > 6.5:
            continue
        comp.append(dict(kepid=k, sep=round(c.sep, 3), pa=round(math.degrees(math.atan2(c.dE, c.dN)) % 360, 1), dE=round(c.dE, 3), dN=round(c.dN, 3),
                         F146=round(float(np.median(mags)), 2), dF146=round(dF, 2), n_exp=len(lst), ext=int(c.ext)))
C = pd.DataFrame(comp)
nh2 = sum(1 for k, l in perexp.items() if len(l) >= 2 and k in P.index)
print(f'hosts with >=2 exposures: {nh2}; hosts with >=1 companion 0.3-4": {C.kepid.nunique()} ; companions: {len(C)}')

if gaia is not None and len(C):
    g = gaia[gaia.tid.isin(P.index)]
    # Gaia primary = brightest within 1.5"; neighbours relative to it
    gm = {}
    for k, gg in g.groupby('tid'):
        pp = gg[gg.dist < 1.5]
        if not len(pp):
            continue
        p = pp.loc[pp.phot_g_mean_mag.idxmin()]; cd = math.cos(math.radians(p.dec))
        gg = gg.assign(ra=gg.ra + gg.pmra.fillna(0) / cd * DT / 3.6e6, dec=gg.dec + gg.pmdec.fillna(0) * DT / 3.6e6) if 'pmra' in gg else gg   # Gaia epoch 2016.0 -> Roman epoch
        p = gg.loc[p.name]
        gm[k] = np.c_[(gg.ra - p.ra) * cd * 3600, (gg.dec - p.dec) * 3600][gg.source_id.to_numpy() != p.source_id]
    ing = []
    for _, c in C.iterrows():
        n = gm.get(c.kepid)
        ing.append(int(n is not None and len(n) > 0 and np.hypot(n[:, 0] - c.dE, n[:, 1] - c.dN).min() < 0.4) if c.kepid in gm else -1)
    C['in_gaia'] = ing
    v = C[C.in_gaia >= 0]
    print(f'companions on hosts with a Gaia primary: {len(v)}; in Gaia DR3: {int((v.in_gaia == 1).sum())}; new (not in Gaia DR3): {int((v.in_gaia == 0).sum())}')
    for lo, hi in ((0.3, 1.0), (1.0, 2.0), (2.0, 4.0)):
        w = v[(v.sep >= lo) & (v.sep < hi)]
        print(f'  sep {lo}-{hi}": {len(w)} companions, {int((w.in_gaia == 0).sum())} not in Gaia DR3; hosts {w.kepid.nunique()}')
C.to_csv(out + '_companions.csv', index=False)

# per-KOI blend test
best = C.sort_values('dF146').groupby('kepid').first() if len(C) else pd.DataFrame()
K = koi[koi.kepid.isin(P.index)].copy()
K['n_comp'] = K.kepid.map(C.groupby('kepid').size() if len(C) else {}).fillna(0).astype(int)
K['min_dF146'] = K.kepid.map(best.dF146 if len(C) else {})
K['min_dF146_sep'] = K.kepid.map(best.sep if len(C) else {})
d = K.koi_depth * 1e-6
K['dm_max'] = -2.5 * np.log10(d.where(d > 0))
# a companion dKp fainter than the primary in Kp, blended into the aperture, mimics depth d only if d * (F_prim + F_comp) / F_comp <= 1
# i.e. d * (1 + 10^(0.4 dKp)) <= 1 (the '1 +' matters for dKp < ~3). dKp is not measured; for red companions Kp-F146 is positive, so
# dKp = dF146 is the most favourable bound, +1 and +2 are progressively more realistic for M dwarfs / reddened background stars.
hostable = lambda dkp: (d * (1.0 + 10 ** (0.4 * dkp)) <= 1.0)
K['can_host_max'] = hostable(K.min_dF146)                   # dKp = dF146 (upper bound)
K['can_host'] = hostable(K.min_dF146 + 1)                   # dKp = dF146 + 1
K['can_host_red'] = hostable(K.min_dF146 + 2)               # dKp = dF146 + 2 (late-M / background giant)
if 'in_gaia' in C:
    newc = C[C.in_gaia == 0].sort_values('dF146').groupby('kepid').first()
    K['min_dF146_new'] = K.kepid.map(newc.dF146); K['can_host_new'] = hostable(K.min_dF146_new + 1)
K.to_csv(out + '_koi.csv', index=False)
K2 = K[K.kepid.isin([k for k, l in perexp.items() if len(l) >= 2])]
print('\nper-KOI (hosts with >=2 exposures):')
for disp, g in K2.groupby('koi_disposition'):
    line = f'  {disp:15s} n={len(g):5d}  with companion 0.3-4": {int((g.n_comp > 0).sum()):4d} ({100 * (g.n_comp > 0).mean():.1f}%)  companion can host (dKp=dF146+1): {int(g.can_host.sum()):4d}  (dKp=dF146): {int(g.can_host_max.sum()):4d}  (dKp=dF146+2): {int(g.can_host_red.sum()):4d}'
    if 'can_host_new' in g:
        line += f'  can host and not in Gaia DR3: {int(g.can_host_new.sum()):4d}'
    print(line)
