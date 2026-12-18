#!/usr/bin/env python3
"""Vetter scorecard, part 1 (first-principles check, 2026-12-16): injections into real Kepler light curves, where the
truth is known by construction. For each quiet star (no KOI / TCE / EB on it) two signals are planted at a random
ephemeris and vetted by every vetter version given, on the identical light curve:
  on   a box transit in PDC and SAP flux (a planet on the target): the vetter should PASS it (completeness)
  off  the same dip plus the photocentre shift a source OFF_ARCSEC away would cause (a blend): each quarter's
       in-transit centroid moves by -depth x (source - target), mapped to pixels through that quarter's own aperture
       WCS. The centroid test should catch it.
Usage: vet_scorecard.py STARS.txt OUT.csv --versions v23=tools/analysis/vet_periodic_v23.py,v24=tools/analysis/vet_periodic.py
       [--seed S] [--cache DIR] [--per-star 1]
Changes after the MAI-2 review (2026-12-17): limb-darkened, cadence-integrated transits with a random impact
parameter (was a box); SAP depth scaled by CROWDSAP (was identical to PDC); known-signal stars dropped by integer KIC
(5 Kirk EBs had slipped in through zero-padded IDs); setup errors written as rows; injected SNR, crowding, number
of quarters, outcome and centroid decision path recorded. Known limits, not fixed: the blend shift assumes the
baseline photocentre is at the target and does not check that the source falls inside each quarter's aperture
(review points 6 and 7), so off-target results measure the centroid test on idealised blends, not real ones.
Code Router review of PR #13 (2026-12-17): draws are seeded per star (SeedSequence([seed, kic])), so shards no longer
repeat the same parameter sequence (S2); --photocentre neighbour (default) puts the out-of-transit photocentre off the
target where the star is crowded: the neighbours' light (1 - CROWDSAP of the aperture) is placed at a random 4-15
arcsec, the photocentre sits at (1 - CROWDSAP) x that point, and every in-transit shift is measured from it: on-target
transits move the photocentre by +aperture dip x photocentre (away from the dimming target, towards the neighbours) and blends by -aperture dip x
(source - photocentre). That is the crowded-star case the vetter meets in real data (S1); --photocentre target keeps
the old idealised model. The neighbours' position is drawn, not read from Gaia, so this tests the vetter's response
to crowding geometry, not any particular star.
Output: one row per (injection, version) with the injected parameters and the vetter's pass / fails / warn / cen_* columns."""
import argparse, csv, importlib.util, math, os, sys
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument('stars'); ap.add_argument('out'); ap.add_argument('--versions', required=True)
ap.add_argument('--seed', type=int, default=20261216); ap.add_argument('--cache', default='lc_cache')
ap.add_argument('--per-star', type=int, default=1)
ap.add_argument('--known', default='data/known/all_known_signals.csv')
ap.add_argument('--photocentre', choices=('neighbour', 'target'), default='neighbour')
a = ap.parse_args()
vers = []
_mods = {}
for item in a.versions.split(','):
    # name=path or name=path@key:value;key:value (verdict cuts, e.g. v25s=vet.py@sec_mode:tier). Versions sharing a path
    # share one module and one vet() per injection; only the verdict is repeated with each version's cuts.
    name, path = item.split('=', 1)
    path, _, cs = path.partition('@')
    cuts = dict(kv.split(':', 1) for kv in cs.split(';') if kv)
    if path not in _mods:
        spec = importlib.util.spec_from_file_location('vp_' + name, path); m = importlib.util.module_from_spec(spec)
        argv, sys.argv = sys.argv, ['x']; spec.loader.exec_module(m); sys.argv = argv
        _mods[path] = m
    vers.append((name, _mods[path], cuts))
vp0 = vers[-1][1]
stars = [l.split()[0] for l in open(a.stars) if l.strip() and not l.startswith('#')]
# a quiet star has no known signal: drop any KIC in the known-signal catalogue, compared as integers (the catalogue
# zero-pads some IDs; review of the scorecard, point 4)
_known = set()
for _r in csv.DictReader(open(a.known)):
    try:
        _known.add(int(_r['kic']))
    except (KeyError, ValueError):
        pass
_drop = [k for k in stars if int(k) in _known]
if _drop:
    print('dropped known-signal stars:', ' '.join(_drop), file=sys.stderr)
stars = [k for k in stars if int(k) not in _known]
KEEP = ('pass', 'fails', 'warn', 'snr', 'snr_clip', 'depth_ppm', 'n_tr', 'cen_sig', 'cen_sig_det', 'cen_offset_pix',
        'cen_offset_pix_det', 'cen_shift_sig', 'cen_offset_ra_arcsec', 'cen_offset_dec_arcsec', 'cen_null_scale')
rows = []


def setup_error(kic, why):
    """one row per (injection, kind, version) that could not be vetted: denominators never come from completed rows
    (review of the scorecard, point 5)"""
    for j in range(a.per_star):
        for kind in ('on', 'off'):
            for name, _, _c in vers:
                rows.append(dict(kic=kic, inj=j, kind=kind, version=name, outcome='setup-error', vet_fails=why))


def box(t, P, ep, dur_d):
    ph = (t - ep + 0.5 * P) % P - 0.5 * P
    return np.abs(ph) < 0.5 * dur_d


U1, U2 = 0.40, 0.25                                   # quadratic limb darkening, a Sun-like Kepler-band star
CAD_D = 29.4244 / 1440.0                              # long-cadence integration time, days
NSUB = 7                                              # sub-samples per cadence (exposure integration)


def _overlap(z, p):
    """area of the unit disk covered by a disk of radius p at centre distance z, over pi p^2 (0..1)"""
    z = np.asarray(z, float); f = np.zeros_like(z)
    full = z <= 1 - p; f[full] = 1.0
    part = (z > 1 - p) & (z < 1 + p)
    zz = z[part]
    k0 = np.arccos(np.clip((p * p + zz * zz - 1) / (2 * p * zz), -1, 1))
    k1 = np.arccos(np.clip((1 - p * p + zz * zz) / (2 * zz), -1, 1))
    area = p * p * k0 + k1 - 0.5 * np.sqrt(np.clip(4 * zz * zz - (1 + zz * zz - p * p) ** 2, 0, None))
    f[part] = area / (math.pi * p * p)
    return f


def transit_model(t, P, ep, dur_d, depth, b):
    """Limb-darkened (quadratic, small-planet intensity at the planet centre) transit, integrated over each
    long cadence. dur_d is the first-to-fourth-contact duration; depth is the central depth that is asked for.
    The chord is crossed at constant speed (P >> duration). Review of the scorecard (MAI-2, point 2)."""
    norm = 1 - U1 / 3 - U2 / 6
    def I(r):
        mu = np.sqrt(np.clip(1 - r * r, 0, 1))
        return (1 - U1 * (1 - mu) - U2 * (1 - mu) ** 2) / norm
    # radius ratio giving the requested central depth at impact b
    p = math.sqrt(depth / max(I(np.array([b]))[0], 1e-3))
    half_chord = math.sqrt(max((1 + p) ** 2 - b * b, 1e-6))
    off = (np.arange(NSUB) + 0.5) / NSUB - 0.5
    flux = np.zeros_like(t)
    for o in off:
        ph = (t + o * CAD_D - ep + 0.5 * P) % P - 0.5 * P
        x = ph / (0.5 * dur_d) * half_chord
        z = np.sqrt(b * b + x * x)
        flux += p * p * _overlap(z, p) * I(np.clip(z, 0, 1))
    return 1 - flux / NSUB


for kic in stars:
    try:
        files = vp0.fetch(int(kic), a.cache)
        base = vp0.load_lc(files)
    except Exception as ex:
        print(kic, 'load failed', str(ex)[:80], file=sys.stderr)
        setup_error(kic, 'load failed: ' + str(ex)[:60]); continue
    t = base['t']
    if not np.isfinite(t).any() or 'cd11' not in base:
        setup_error(kic, 'no finite time or no aperture WCS'); continue
    rng = np.random.default_rng(np.random.SeedSequence([a.seed, int(kic)]))   # per star: independent of sharding (S2)
    for j in range(a.per_star):
        P = float(math.exp(rng.uniform(math.log(1.0), math.log(40.0))))
        ep = float(np.nanmin(t) + rng.uniform(0, P))
        dur_h = float(np.clip(3.0 * (P / 5.0) ** (1 / 3) * rng.uniform(0.7, 1.3), 1.0, 12.0))
        depth = float(math.exp(rng.uniform(math.log(80e-6), math.log(3000e-6))))
        off = float(rng.uniform(4.0, 15.0)); pa = float(rng.uniform(0, 2 * math.pi))
        b = float(rng.uniform(0.0, 0.9))
        nb_off = float(rng.uniform(4.0, 15.0)); nb_pa = float(rng.uniform(0, 2 * math.pi))       # neighbours' light centre
        src = np.array([off * math.sin(pa), off * math.cos(pa)]) / 3600.0          # (dRA cos dec, dDec), deg
        model = transit_model(t, P, ep, dur_h / 24, depth, b)
        intr = model < 1 - 1e-9                                                     # cadences touched by the transit
        # PDC removes the crowding (CROWDSAP) that SAP keeps, so a transit on the target is shallower in SAP by
        # CROWDSAP (review of the scorecard, point 3); per-quarter values, NaN -> 1
        crowd_raw = base['crowd'] if 'crowd' in base else np.full(t.size, np.nan)
        crowd = np.where(np.isfinite(crowd_raw), crowd_raw, 1.0)
        dip = 1 - model
        oot = np.isfinite(base['pdc']) & ~box(t, P, ep, 3 * dur_h / 24)
        sig = 1.4826 * np.nanmedian(np.abs(base['pdc'][oot] - np.nanmedian(base['pdc'][oot]))) if oot.any() else np.nan
        inj_snr = float(np.nansum(dip[np.isfinite(base['pdc'])] ** 2) ** 0.5 / sig) if sig and np.isfinite(sig) else np.nan
        # out-of-transit photocentre relative to the target, sky deg, per cadence (crowding differs by quarter)
        nb = np.array([nb_off * math.sin(nb_pa), nb_off * math.cos(nb_pa)]) / 3600.0
        pc_frac = (1 - crowd) if a.photocentre == 'neighbour' else np.zeros_like(crowd)
        # what the vetter can see of a blend: the source's offset from the out-of-transit photocentre, not from the target
        # (median over in-transit cadences); bins use it (DeepSeek re-review of the summary)
        pcm = np.outer(pc_frac[intr], nb) if intr.any() else np.zeros((1, 2))
        eff_off = float(np.median(np.hypot(*(src[None, :] - pcm).T))) * 3600.0
        cov = dict(crowd_med=round(float(np.nanmedian(crowd_raw)), 4) if np.isfinite(crowd_raw).any() else '', n_quarters=int(len(np.unique(base['q'][np.isfinite(t)]))),
                   impact_b=round(b, 3), photocentre_arcsec=round(float(np.nanmedian(pc_frac)) * nb_off, 2), off_from_photocentre_arcsec=round(eff_off, 2),
                   injected_snr=round(inj_snr, 2) if np.isfinite(inj_snr) else '')
        for kind in ('on', 'off'):
            lc = {k: v.copy() for k, v in base.items()}
            lc['pdc'] = lc['pdc'] * (1 - dip)
            lc['sap'] = lc['sap'] * (1 - dip * crowd)
            if kind == 'off' or a.photocentre == 'neighbour':
                for q in np.unique(lc['qt']):
                    sel = (lc['qt'] == q) & intr
                    if not sel.any():
                        continue
                    i0 = np.flatnonzero(lc['qt'] == q)[0]
                    cd = np.array([[lc['cd11'][i0], lc['cd12'][i0]], [lc['cd21'][i0], lc['cd22'][i0]]])
                    if not np.all(np.isfinite(cd)):
                        continue
                    # photocentre moves away from the dimming source, in proportion to the dip at each cadence
                    # (limb darkening, ingress/egress), not the central depth (DeepSeek review 2026-12-17)
                    # the flux-weighted centroid follows the WHOLE aperture's fractional dip, dip x CROWDSAP (the SAP
                    # dip above), not the PDC depth (DeepSeek check of the fix, 2026-12-17); the shift points away
                    # from the dimming source as seen from the photocentre: -(source - photocentre), with the target
                    # at the origin for on-target transits (Code Router review, S1)
                    ap_dip = dip[sel] * crowd[sel]
                    pc = np.outer(pc_frac[sel], nb)                                   # photocentre per cadence, deg
                    s_rel = (src if kind == 'off' else np.zeros(2))[None, :] - pc
                    dpix = np.linalg.solve(cd, (-(ap_dip[:, None] * s_rel)).T)        # 2 x n pixels
                    lc['cx'][sel] += dpix[0]; lc['cy'][sel] += dpix[1]
            c = dict(kic=kic, period_d=P, epoch_mjd=ep, duration_h=dur_h)
            _vet = {}
            for name, m, cuts in vers:
                try:
                    if id(m) not in _vet:
                        try:
                            _vet[id(m)] = m.vet(c, files, (), _lc={k: v.copy() for k, v in lc.items()})[0]
                        except Exception as ex:
                            _vet[id(m)] = ex
                    if isinstance(_vet[id(m)], Exception):
                        raise _vet[id(m)]
                    o = dict(_vet[id(m)])
                    if cuts:
                        m.verdict(o, 3, cuts=cuts)
                    else:
                        m.verdict(o, 3)
                    if hasattr(m, 'round_row'):
                        m.round_row(o)          # rounded after the verdict, as vet_periodic writes it
                except Exception as ex:
                    o = dict(fails=f'error: {str(ex)[:60]}', **{'pass': 0})
                r = dict(kic=kic, inj=j, kind=kind, version=name, period_d=round(P, 5), epoch_mjd=round(ep, 5),
                         duration_h=round(dur_h, 2), depth_ppm=round(depth * 1e6, 1), off_arcsec=round(off, 2) if kind == 'off' else 0,
                         pa_deg=round(math.degrees(pa), 1) if kind == 'off' else '')
                r.update(cov)
                r.update({('vet_' + k): o.get(k, '') for k in KEEP})
                fl = str(o.get('fails', '')); wn = str(o.get('warn', ''))
                # mutually exclusive outcomes (review of the scorecard, point 9)
                r['outcome'] = ('error' if fl.startswith('error') else 'pass' if o.get('pass') == 1 and not wn
                                else 'pass-with-warning' if o.get('pass') == 1 else 'fail')
                # which centroid rule decided (review of the scorecard, pooled fallback point)
                r['cen_path'] = ('pooled' if 'centroid-offset-pooled' in fl or o.get('cen_indeterminate') == 1
                                 or o.get('cen_offset_indeterminate') == 1 or o.get('cen_offset_uncalibrated') == 1
                                 else 'per-quarter')
                for k in ('cen_indeterminate', 'cen_offset_indeterminate', 'cen_offset_uncalibrated'):
                    r['vet_' + k] = o.get(k, '')
                rows.append(r)
    print(kic, 'done', flush=True)
os.makedirs(os.path.dirname(a.out) or '.', exist_ok=True)
with open(a.out, 'w', newline='') as f:
    cols = []
    for r in rows:
        cols += [k for k in r if k not in cols]
    w = csv.DictWriter(f, fieldnames=cols or ['kic'], restval=''); w.writeheader(); w.writerows(rows)
