"""Merge blend_image.py results per target: confirmed companions, contrast curve, delta-m_max blend test.

usage: blend_report.py TARGETS.csv IMGDIR CC_OUTDIR OUT.csv
  TARGETS.csv: id,ra,dec[,kepmag,depth_ppm,...]; depth_ppm = observed transit depth (optional)
A companion is "confirmed" when it is found in >= 2 exposures within 0.2" (or in the only exposure).
Sources at 1.25-1.65" that appear at >= 3 position angles in one exposure are flagged 'psf-ring'
(the F146 PSF residual has a ring of knots there for stars with saturated cores).
Contrast curve per target = the shallowest (most conservative) 5-sigma delta-mag over exposures with
>= 30 PSF stars (all exposures if none qualifies), written as CC_OUTDIR/<id>_F146.csv in the
TRICERATOPS format "separation_arcsec,delta_mag" with no header; the saturated core (below the first
measured separation) is written as delta_mag 0 = no constraint.
Blend test: a companion dKp magnitudes fainter than the target, blended into the aperture, can produce an observed depth d only if
d * (1 + 10^(0.4 dKp)) <= 1 (flux dilution F_c/(F_p+F_c); dm_max = -2.5 log10(d) is the large-dKp limit). dKp is bracketed from dF146: optical contrast is at least the
near-IR contrast for a redder (cooler/background-reddened) companion, so dKp >= dF146 is the usual case;
we report the needed eclipse depth d*(1+10^(0.4 dKp)) for dKp = dF146 (the most favourable bound, optimistic),
dF146 + 1 and dF146 + 2 (late-M / reddened background companions).
"""
import sys, csv, json, glob, math, os
import numpy as np

# fixed-PA residuals of saturated stars' PSF (empirical, from the Kepler-tile audit): companions at dF146 6-8, 1.2-1.6" on these PAs are flagged psf_art
SPIKE_PA = [11, 25, 51, 95, 117, 130, 165, 190, 214, 230, 262, 287, 312, 357]
tg = {t['id']: t for t in csv.DictReader(open(sys.argv[1]))}; img, ccdir, out = sys.argv[2:5]
os.makedirs(ccdir, exist_ok=True)
rows = []
for tid, t in tg.items():
    rs = [json.load(open(f)) for f in sorted(glob.glob(f'{img}/{tid}__*.json'))]
    ok = [r for r in rs if r.get('status') == 'ok']
    if not ok:
        rows.append(dict(id=tid, n_exp=len(rs), status=(rs[0]['status'] if rs else 'not covered'))); continue
    best = [r for r in ok if r['n_psf_stars'] >= 30] or ok
    pm = float(np.median([r['primary_mag'] for r in best]))
    # contrast curve: most conservative over the good exposures
    seps = sorted({c[0] for r in best for c in r['contrast']})
    cc = []
    for s in seps:
        v = [c[1] for r in best for c in r['contrast'] if c[0] == s]
        if len(v) == len(best):
            cc.append((s, min(v)))
    with open(f'{ccdir}/{tid}_F146.csv', 'w') as f:
        if cc:
            f.write(f'0.0,0.0\n{cc[0][0] - 0.01:.3f},0.0\n')
            for s, d in cc:
                f.write(f'{s:.3f},{d:.3f}\n')
    # companions
    for r in ok:
        ring = [c for c in r['companions'] if 1.25 <= c['sep'] <= 1.65]
        for c in r['companions']:
            c['ring'] = len(ring) >= 3 and 1.25 <= c['sep'] <= 1.65
    comps = []
    for i, r in enumerate(ok):
        for c in r['companions']:
            if c.get('used'):
                continue
            grp = [c]
            for r2 in ok[i + 1:]:
                for c2 in r2['companions']:
                    if not c2.get('used') and math.hypot(c['dE'] - c2['dE'], c['dN'] - c2['dN']) < 0.2:
                        c2['used'] = True; grp.append(c2); break
            if len(grp) >= min(2, len(ok)):
                comps.append(dict(sep=np.mean([g['sep'] for g in grp]), pa=grp[0]['pa'], dE=np.mean([g['dE'] for g in grp]), dN=np.mean([g['dN'] for g in grp]),
                                  dF146=float(np.median([g['mag'] for g in grp])) - pm, n=len(grp), ring=all(g['ring'] for g in grp),
                                  snr=max(g['snr'] for g in grp)))
    depth = float(t['depth_ppm']) * 1e-6 if t.get('depth_ppm') not in (None, '') else None
    dmmax = -2.5 * math.log10(depth) if depth else None
    base = dict(id=tid, n_exp=len(ok), status='ok', primary_F146=round(pm, 2), n_sat=max(r['n_saturated_core'] for r in ok),
                inner_sep=cc[0][0] if cc else None, cc_0p5=next((d for s, d in cc if abs(s - 0.5) < 0.01), None),
                cc_1p0=next((d for s, d in cc if abs(s - 1.0) < 0.01), None), cc_2p0=next((d for s, d in cc if abs(s - 2.0) < 0.01), None),
                depth_ppm=t.get('depth_ppm', ''), dm_max=round(dmmax, 2) if dmmax else None)
    if not comps:
        rows.append(dict(base, n_comp=0))
    for c in sorted(comps, key=lambda c: c['sep']):
        # flux dilution: d_obs = d_comp * F_c / (F_p + F_c)  ->  d_comp = d_obs * (1 + 10^(0.4 dKp))
        need = lambda off: depth * (1.0 + 10 ** (0.4 * (c['dF146'] + off))) if depth else None
        need0, need1, need2 = need(0), need(1), need(2)
        art = int(c['ring'] or (6.0 <= c['dF146'] <= 8.0 and 1.2 <= c['sep'] <= 1.6 and min(abs((c['pa'] - a + 180) % 360 - 180) for a in SPIKE_PA) < 4))
        rows.append(dict(base, n_comp=len(comps), sep=round(c['sep'], 2), pa=c['pa'], dE=round(c['dE'], 2), dN=round(c['dN'], 2),
                         dF146=round(c['dF146'], 2), n_det=c['n'], snr=c['snr'], psf_ring=int(c['ring']),
                         psf_art=art,
                         ecl_needed_dKp_eq_dF146=round(need0, 4) if need0 else None,
                         ecl_needed_dKp_plus1=round(need1, 4) if need0 else None,
                         ecl_needed_dKp_plus2=round(need2, 4) if need0 else None,
                         can_host=('' if need0 is None else 'yes' if need2 <= 1 else 'if dKp<=dF146+1' if need1 <= 1 else 'only if dKp~dF146' if need0 <= 1 else 'no')))
keys = []
for r in rows:
    keys += [k for k in r if k not in keys]
w = csv.DictWriter(open(out, 'w'), fieldnames=keys); w.writeheader(); w.writerows(rows)
print(len(rows), 'rows;', sum(1 for r in rows if r.get('status') == 'ok' and r.get('n_comp', 0) == 0), 'targets with no companion')
