#!/usr/bin/env python3
"""Vetting gates for glow-search candidates (review findings 3 and 4). Search rows are not changed; this is a
separate step run on the rows worth a look (e.g. pass == 1 at a high z), and a planet claim needs every gate
passed (docs/glow_search_plan.md, "What a detection claim needs"). Passing is necessary, not sufficient:
a perfectly coherent starspot or a blend inside one Kepler pixel is not excluded by photometry; RVs are.

Gates, per candidate row (kic, period_d):
  crowding   CROWDSAP (FITS extension 1 header, median over quarters) >= --crowd-min (0.95). Reported with
             blend_amp_frac = the fractional amplitude a contaminant carrying 1 - CROWDSAP of the aperture flux would
             need to make the observed SAP modulation (a background ellipsoidal / reflection binary reaches 1e-3 to
             1e-1, so a value in that range means "a blend is possible": decided by the centroid gate, then by pixel
             data, tools/analysis/diff_image_periodic.py).
  sap        SAP vs PDCSAP: harmonics 1-2 at P fitted jointly with the per-segment trends in both fluxes. PDC
             removes the crowding share, so on-target the SAP coefficients are CROWDSAP x the PDC ones; fails when
             the 4-vector difference is significant (chi2_4 > 18.5, p < 1e-3; SAP's own red-noise factor) and > 25 %
             of the PDC amplitude: PDC created, removed or reshaped the signal.
  centroid   flux-weighted centroids (MOM_CENTR1/2), detrended per segment, regressed on the PDC model shape at P,
             per observing season (the pixel axes turn by 90 deg each quarter): alpha = d(centroid) / d(flux/F) is
             the source's offset from the flux centroid (pixels). Fails (0) when a season, or the inverse-variance
             mean of the seasons' |alpha|, is > 3 sigma (red-noise scaled) and > 0.25 pix (~1 arcsec);
             inconclusive (-1, not a pass) when 3 sigma of that mean exceeds 1 pixel (4 arcsec), as for most
             signals of tens of ppm on bright, jittery targets; passes (1) otherwise. Moment centroids are biased low
             by the aperture edge, so even a pass is not a pixel-level localisation.
  spot       before any subtraction: the strongest 0.25-25 d Lomb-Scargle period of the detrended PDC flux and
             whether it is P, P/2 or 2P (spot_dominant: the signal is the star's main variability, so a stable
             coherent spot at Prot = P or 2P is not excluded; noted, cannot fail on photometry alone); a rotation
             catalogue period (--prot-csv) at P, P/2 or 2P fails; and the sideband excess: after the coherent
             3-harmonic fit at P is removed, the median 2-harmonic dchi2 within 2/T..min(0.1 f, 0.05 c/d) of f
             over that 0.15-0.3 f away (2-h bins). Spot evolution and differential rotation leave power beside f, a
             companion does not: fails above --sideband-max (2.0).
  mass       not a gate, a reminder: m_ellip_mj / m_beam_mj of the search are M sin^2 i / M sin i for undiluted light,
             minimum masses; for a blend the companion's mass is larger by roughly 1 / (1 - CROWDSAP).
vet_pass = all four gates pass (centroid 1; -1 inconclusive does not pass).

Usage: glow_vet.py --candidates candidates.csv --cache DIR --out vet.csv [--known data/known/dr25_koi_ephem.csv]
                   [--prot-csv kic,prot.csv] [--only-pass] [--zmin 100] [--workers 4]
"""
import argparse, csv, math, os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import glow_search as gs  # noqa: E402

PIX_ARCSEC = 3.98
DEFAULTS = dict(crowd_min=0.95, sap_chi2=18.47, sap_frac=0.25, offset_max=0.25, cen_sig=3.0, offset_limit=1.0,
                sideband_max=2.0, rot_tol=0.05)
FIELDS = ['kic', 'rank', 'period_d', 'z', 'crowdsap', 'crowdsap_min', 'flfrcsap', 'blend_amp_frac',
          'pdc_amp1_ppm', 'pdc_amp2_ppm', 'sap_amp1_ppm', 'sap_amp2_ppm', 'sap_pdc_ratio', 'sap_chi2', 'sap_frac',
          'cen_offset_pix', 'cen_offset_err', 'cen_offset_sig', 'cen_offset_arcsec', 'cen_seasons',
          'prot_pre', 'amp_pre_ppm', 'spot_dominant', 'prot_cat', 'cat_match', 'sideband_excess',
          'gate_crowding', 'gate_sap', 'gate_centroid', 'gate_spot', 'vet_fails', 'vet_pass', 'note']


def load_vet(files):
    """Per quarter (quality 0, finite PDCSAP and SAP): time, PDCSAP and SAP relative flux, moment centroids
    (pixels, quarter median removed), quarter, season; CROWDSAP / FLFRCSAP per quarter."""
    from astropy.io import fits
    cols = {k: [] for k in ('t', 'pdc', 'sap', 'cx', 'cy', 'q', 'season')}
    crowd, flfrc = [], []
    for fn in sorted(files):
        with fits.open(fn) as h:
            d = h[1].data
            qn = int(h[0].header.get('QUARTER', -1))
            se = h[0].header.get('SEASON')
            se = int(se) if isinstance(se, (int, float)) else (qn + 2) % 4
            for k, arr in (('CROWDSAP', crowd), ('FLFRCSAP', flfrc)):
                v = h[1].header.get(k)
                if isinstance(v, (int, float)) and np.isfinite(v):
                    arr.append(float(v))
            t = np.asarray(d['TIME'], float)
            p = np.asarray(d['PDCSAP_FLUX'], float); s = np.asarray(d['SAP_FLUX'], float)
            names = d.columns.names
            cx = np.asarray(d['MOM_CENTR1'], float) if 'MOM_CENTR1' in names else np.full(t.size, np.nan)
            cy = np.asarray(d['MOM_CENTR2'], float) if 'MOM_CENTR2' in names else np.full(t.size, np.nan)
            qual = np.asarray(d['SAP_QUALITY'], int)
        ok = np.isfinite(t) & np.isfinite(p) & np.isfinite(s) & (qual == 0)
        if ok.sum() < 100:
            continue
        cols['t'].append(t[ok]); cols['pdc'].append(p[ok] / np.median(p[ok]) - 1)
        cols['sap'].append(s[ok] / np.median(s[ok]) - 1)
        for k, v in (('cx', cx[ok]), ('cy', cy[ok])):
            cols[k].append(v - np.nanmedian(v) if np.any(np.isfinite(v)) else v)
        cols['q'].append(np.full(ok.sum(), qn)); cols['season'].append(np.full(ok.sum(), se))
    if not cols['t']:
        return None
    out = {k: np.concatenate(v) for k, v in cols.items()}
    o = np.argsort(out['t'], kind='stable')
    out = {k: v[o] for k, v in out.items()}
    out['crowdsap'] = np.array(crowd); out['flfrcsap'] = np.array(flfrc)
    return out


def sideband_excess(t, r, dy, P, win_far=(0.15, 0.3), nprobe=32):
    """Median 2-harmonic dchi2 near f (2/T .. min(0.1 f, 0.05)) over far from f (0.15-0.3 f), on the residual of
    the coherent 3-harmonic fit at P, 2-h bins."""
    c, _, _ = gs.harmonic_fit(t, r, dy, P, (1, 2, 3))
    res = r - gs.harmonic_model(t, c, P, 3)
    tb, yb, db = gs.bin_lc(t, res, dy)
    f0 = 1.0 / P
    T = t.max() - t.min()
    lo, hi = 2.0 / T, min(0.1 * f0, 0.05)
    if hi <= lo:
        return np.nan
    d_near = np.linspace(lo, hi, nprobe // 2)
    d_far = np.linspace(win_far[0] * f0, win_far[1] * f0, nprobe // 2)
    def med(ds):
        fs = np.r_[f0 - ds, f0 + ds]
        fs = fs[fs > 1.0 / T]
        return float(np.nanmedian([gs.harmonic_fit(tb, yb, db, 1.0 / fr, (1, 2))[2] for fr in fs]))
    far = med(d_far)
    return med(d_near) / far if far > 0 else np.nan


def vet_row(row, v, ephems=(), prot_cat=np.nan, cu=None, trend_scale=15.0):
    """All gates for one candidate (row: dict with period_d, optionally kic/rank/z) on one star's vet data v."""
    cu = dict(DEFAULTS, **(cu or {}))
    P = float(row['period_d']); fr = 1.0 / P
    t = v['t']
    keep = ~gs.known_mask(t, ephems) if len(ephems) else np.ones(t.size, bool)
    sel = {k: v[k][keep] for k in ('t', 'pdc', 'sap', 'cx', 'cy', 'q', 'season')}
    t, q = sel['t'], sel['q']
    seg = gs.segments(t, q)
    out = dict(kic=row.get('kic', ''), rank=row.get('rank', ''), period_d=P, z=row.get('z', ''))
    crowd = float(np.median(v['crowdsap'])) if v['crowdsap'].size else np.nan
    out['crowdsap'] = crowd
    out['crowdsap_min'] = float(np.min(v['crowdsap'])) if v['crowdsap'].size else np.nan
    out['flfrcsap'] = float(np.median(v['flfrcsap'])) if v['flfrcsap'].size else np.nan
    # PDC and SAP, each detrended (clip mask from PDC), joint harmonic fits
    rp, kp = gs.detrend(t, sel['pdc'], seg, trend_scale)
    rs, ks = gs.detrend(t, sel['sap'], seg, trend_scale)
    k = kp & ks
    t, q, seg, season = t[k], q[k], seg[k], sel['season'][k]
    pdc, sap, rp, rs = sel['pdc'][k], sel['sap'][k], rp[k], rs[k]
    dyp, dys = gs.quarter_noise(rp, q), gs.quarter_noise(rs, q)
    cp, covp, _ = gs.joint_fit(t, pdc, dyp, seg, P, (1, 2), trend_scale)
    cs, covs, _ = gs.joint_fit(t, sap, dys, seg, P, (1, 2), trend_scale)
    redp = gs.residual_red(t, rp, dyp, fr)[0]
    reds = gs.residual_red(t, rs, dys, fr)[0]
    ap1, ap2 = math.hypot(cp[1], cp[2]), math.hypot(cp[3], cp[4])
    as1, as2 = math.hypot(cs[1], cs[2]), math.hypot(cs[3], cs[4])
    out.update(pdc_amp1_ppm=ap1 * 1e6, pdc_amp2_ppm=ap2 * 1e6, sap_amp1_ppm=as1 * 1e6, sap_amp2_ppm=as2 * 1e6)
    cr = crowd if np.isfinite(crowd) else 1.0
    dvec = cs[1:5] - cr * cp[1:5]
    C = covs[1:5, 1:5] * reds + cr * cr * covp[1:5, 1:5] * redp
    try:
        chi = float(dvec @ np.linalg.solve(C, dvec))
    except np.linalg.LinAlgError:
        chi = np.nan
    pamp = math.hypot(ap1, ap2)
    out['sap_pdc_ratio'] = math.hypot(as1, as2) / pamp if pamp > 0 else np.nan
    out['sap_chi2'] = chi
    out['sap_frac'] = float(np.linalg.norm(dvec) / (cr * pamp)) if pamp > 0 else np.nan
    sap_amp = max(as1, as2)
    out['blend_amp_frac'] = sap_amp / (1 - crowd) if np.isfinite(crowd) and crowd < 1 else np.nan
    # centroid: regression on the PDC model shape, per season
    m = gs.harmonic_model(t, cp, P, 2)
    offs, sigs, used = [], [], []
    mm = float(np.sum(m * m))
    for s_ in np.unique(season):
        i = season == s_
        if i.sum() < 500 or mm == 0:
            continue
        a_, e_ = [], []
        for key in ('cx', 'cy'):
            c_ = sel[key][k][i]
            ti, qi, segi, mi = t[i], q[i], seg[i], m[i]
            good = np.isfinite(c_)
            if good.sum() < 500:
                break
            ti, qi, segi, mi, c_ = ti[good], qi[good], segi[good], mi[good], c_[good]
            rc, kc = gs.detrend(ti, c_, segi, trend_scale)
            ti, qi, mi, rc = ti[kc], qi[kc], mi[kc], rc[kc]
            dc = gs.quarter_noise(rc, qi)
            w = 1.0 / dc ** 2
            den = float(np.sum(w * mi * mi))
            if den <= 0:
                break
            alpha = float(np.sum(w * rc * mi) / den)
            red_c = gs.residual_red(ti, rc, dc, fr)[0]
            a_.append(alpha); e_.append(math.sqrt(red_c / den) if np.isfinite(red_c) else math.sqrt(1 / den))
        if len(a_) == 2:
            off = math.hypot(*a_)
            err = math.sqrt((a_[0] * e_[0]) ** 2 + (a_[1] * e_[1]) ** 2) / off if off > 0 else math.hypot(*e_)
            offs.append(off); sigs.append(off / err if err > 0 else np.nan); used.append(int(s_))
    cen_err = np.nan
    if offs:
        errs = np.array([o / s_ if s_ > 0 else np.inf for o, s_ in zip(offs, sigs)])
        wts = 1.0 / errs ** 2
        cen_err = float(1.0 / math.sqrt(np.sum(wts))) if np.sum(wts) > 0 else np.inf
        mean_off = float(np.sum(wts * np.array(offs)) / np.sum(wts)) if np.sum(wts) > 0 else np.nan
        out.update(cen_offset_pix=mean_off, cen_offset_err=cen_err, cen_offset_sig=mean_off / cen_err,
                   cen_offset_arcsec=mean_off * PIX_ARCSEC,
                   cen_seasons=' '.join(f'{u}:{o:.3f}/{s:.1f}' for u, o, s in zip(used, offs, sigs)))
    else:
        out.update(cen_offset_pix=np.nan, cen_offset_err=np.nan, cen_offset_sig=np.nan, cen_offset_arcsec=np.nan,
                   cen_seasons='')
    # spot / rotation, before any subtraction
    prot, amp = gs.rotation_estimate(t, rp, q)
    out['prot_pre'], out['amp_pre_ppm'] = prot, amp
    rel = lambda pr: [lab for mult, lab in ((1.0, 'P'), (0.5, 'P/2'), (2.0, '2P'))
                      if np.isfinite(pr) and abs(P * mult / pr - 1) < cu['rot_tol']]
    out['spot_dominant'] = ' '.join(rel(prot))
    out['prot_cat'] = prot_cat
    out['cat_match'] = ' '.join(rel(prot_cat))
    out['sideband_excess'] = sideband_excess(t, rp, dyp, P)
    # gates
    g_crowd = bool(np.isfinite(crowd) and crowd >= cu['crowd_min'])
    g_sap = not (chi > cu['sap_chi2'] and out['sap_frac'] > cu['sap_frac']) and np.isfinite(chi)
    cen_off = bool(offs) and (any(o > cu['offset_max'] and s > cu['cen_sig'] for o, s in zip(offs, sigs)) or
                              (out['cen_offset_pix'] > cu['offset_max'] and out['cen_offset_sig'] > cu['cen_sig']))
    # 1 on target within the precision, 0 offset, -1 inconclusive: the centroids cannot locate the source to
    # --offset-limit (3 sigma), as for most signals of tens of ppm: pixel-level difference images are then needed
    g_cen = 0 if cen_off else (1 if np.isfinite(cen_err) and 3 * cen_err <= cu['offset_limit'] else -1)
    g_spot = not out['cat_match'] and not (out['sideband_excess'] > cu['sideband_max'])
    fails = [n for n, g in (('crowding', g_crowd), ('sap', g_sap), ('spot', g_spot)) if not g]
    if g_cen != 1:
        fails.append('centroid' if g_cen == 0 else 'centroid-inconclusive')
    notes = []
    if out['spot_dominant']:
        notes.append('signal is the dominant variability: a coherent spot at P or 2P is not excluded')
    if np.isfinite(out['blend_amp_frac']) and out['blend_amp_frac'] < 0.3:
        notes.append('a contaminant binary could make this amplitude')
    notes.append('masses are minimum masses (sin i, dilution)')
    out.update(gate_crowding=int(g_crowd), gate_sap=int(g_sap), gate_centroid=g_cen, gate_spot=int(g_spot),
               vet_fails=' '.join(fails), vet_pass=int(not fails), note='; '.join(notes))
    return out


def _star(job):
    kic, rows, cache, eph, prot, cu = job
    try:
        d = os.path.join(cache, f'{kic:09d}')
        if os.path.exists(os.path.join(d, 'MANIFEST')):
            files = [os.path.join(d, x) for x in open(os.path.join(d, 'MANIFEST')).read().split()]
        else:
            from vet_events import fetch
            files = fetch(kic, cache)
        v = load_vet(files)
        if v is None:
            return kic, [], 'no-data'
        return kic, [vet_row(r, v, eph, prot, cu) for r in rows], 'ok'
    except Exception as e:  # noqa: BLE001
        return kic, [], f'error: {type(e).__name__}: {e}'[:200]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--candidates', required=True); ap.add_argument('--cache', required=True)
    ap.add_argument('--out', required=True); ap.add_argument('--known'); ap.add_argument('--prot-csv')
    ap.add_argument('--only-pass', action='store_true'); ap.add_argument('--zmin', type=float, default=0.0)
    ap.add_argument('--workers', type=int, default=1)
    a = ap.parse_args(argv)
    known, prot = gs.read_known(a.known), gs.read_prot(a.prot_csv)
    by = {}
    with open(a.candidates) as fh:
        for r in csv.DictReader(fh):
            try:
                if a.only_pass and int(r.get('pass') or 0) != 1:
                    continue
                if float(r.get('z') or 'inf') < a.zmin:
                    continue
                by.setdefault(int(r['kic']), []).append(r)
            except (KeyError, ValueError):
                continue
    jobs = [(kic, rows, a.cache, [(P, ep, dur) for P, ep, dur, _ in known.get(kic, [])], prot.get(kic, np.nan), None)
            for kic, rows in by.items()]
    bad = 0
    with open(a.out, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS, extrasaction='ignore')
        w.writeheader()
        if a.workers > 1:
            from concurrent.futures import ProcessPoolExecutor
            with ProcessPoolExecutor(a.workers) as ex:
                it = ex.map(_star, jobs, chunksize=1)
                for kic, rows, st in it:
                    bad += st != 'ok'
                    for r in rows:
                        w.writerow(gs.fmt(r))
        else:
            for j in jobs:
                kic, rows, st = _star(j)
                bad += st != 'ok'
                for r in rows:
                    w.writerow(gs.fmt(r))
    print(f'{len(jobs)} stars, {bad} not vetted', file=sys.stderr)
    return 0


if __name__ == '__main__':
    sys.exit(main())
