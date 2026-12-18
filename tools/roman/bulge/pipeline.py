"""End-to-end Roman bulge transit pipeline on one cutout time series (fetch_series.py output).

  photometry  psfphot.run (dithered commissioning data; GBTDS fixed pointing: psfphot.FixedSolver)
  cleaning    lc.clean: ensemble common mode, detrend, empirical sigma; lc.beta_func per star
  search      search.search_star per star: single-event box scan always; fold (kfold) over periods when the
              baseline allows >= 2 transits; flipped events from the same fold (min MES / min SES)
  vetting     vet.single_cuts / vet.periodic_cuts, identical for real and flipped
  injection   --inject N: box transits injected into the PIXELS of N stars (PSF-shaped, scaled by each star's
              reference flux), photometry and cleaning rerun with the same star list, recovery = SES >= thr
              within the injected window; expected SNR = search.mes_at on the noise-free model with the star's
              own weights and beta, i.e. the statistic the search thresholds
Writes OUT/summary.json (aggregate only: safe to publish) and OUT/events.json + OUT/lcs.npz (star-level,
PRIVATE: keep local).
usage: pipeline.py SERIES.npz OUT [--inject N] [--thr 7] [--cad-min 1.3676] [--durs 0.5,1,2,4] [--seed 1]
"""
import argparse
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lc as LC  # noqa: E402
import psfphot  # noqa: E402
import search as S  # noqa: E402
import vet as V  # noqa: E402


def photometry_to_lcs(ph, cad_min, line=True):
    t = ph['t']
    good = ph['good_frames']
    F, eF = ph['F'][:, good], ph['eF'][:, good]
    t = t[good]
    cl = LC.clean(t, F, eF, line=line)
    use = np.isfinite(cl['rms']) & (np.isfinite(cl['f']).mean(1) >= 0.7) & ~ph['saturated'] & (ph['Fmed'] > 0)
    betas = [LC.beta_func(cl['f'][i] - 1, t, cad_min / 1440) if use[i] else (lambda L: 1.0) for i in range(len(F))]
    return t, cl, use, betas


def search_all(t, cl, use, betas, durs, cad_min, pmin, pmax):
    out = []
    for i in range(len(cl['f'])):
        if not use[i]:
            out.append(None)
            continue
        out.append(S.search_star(t, cl['f'][i], cl['sig'][i], betas[i], durs, cad_min, pmin, pmax))
    return out


def vet_all(t, cl, use, betas, res, ph, durs, cad_min, thr):
    F, Sg = cl['f'], cl['sig']
    xy = np.c_[ph['x'], ph['y']]
    Fmed = ph['Fmed']
    cad = cad_min / 1440
    bL = {D: np.array([betas[i](max(1, int(round(D / 24 / cad)))) for i in range(len(F))]) for D in durs}
    Fu = np.where(use[:, None], F, np.nan)
    frac_t = {(D, fl): V.common_fraction(t, Fu, Sg, bL[D], D / 24, flip=fl) for D in durs for fl in (False, True)}
    ev = []
    for i, r in enumerate(res):
        if r is None:
            continue
        for flip, key in ((False, ''), (True, '_f')):
            e = dict(snr=r['ses' + key], t0=r.get('ses_t0' + key, np.nan), D=r.get('ses_D' + key, durs[0]), dep=r.get('ses_dep' + key, 0.0))
            if e['snr'] < 5:
                continue
            fails = V.single_cuts(i, dict(e, D=e['D'] / 24), t, F, Sg, bL[e['D']], Fmed, xy, {e['D'] / 24: frac_t[(e['D'], flip)]}, thr, flip)
            ev.append(dict(i=i, kind='single', flip=flip, fails=fails, **e))
        if r.get('mes', 0) >= 5 or r.get('mes_f', 0) >= 5:
            for flip, key in ((False, ''), (True, '_f')):
                if r.get('mes' + key, 0) < 5:
                    continue
                e = dict(mes=r['mes' + key], P=r['P' + key], t0=r['t0' + key], D=r['D' + key], dep=r['dep' + key],
                         n_tr=r['n_tr' + key], ses_max_in=r['ses_max_in' + key])
                L = max(1, int(round(e['D'] / 24 / cad)))
                f = 2 - F[i] if flip else F[i]
                fails = V.periodic_cuts(e, t, f, Sg[i], betas[i](L), thr)
                ev.append(dict(i=i, kind='periodic', flip=flip, fails=fails, snr=e['mes'], **e))
    return ev


def inject_pixels(z, ph, idx, rng, durs, depths, min_pts=3):
    """Copy of the series with PSF-shaped box transits subtracted from the pixels of stars idx."""
    psf = psfphot.EPSF(ph['psf'], int(ph['psf_half']), int(ph['psf_over']))
    data = z['data'].astype(np.float64).copy()
    t = z['t_bjd']
    inj = []
    for i, dep in zip(idx, depths):
        D = rng.choice(durs) / 24
        for _ in range(100):  # centre on the data so the window holds >= min_pts frames (bursty cadences)
            tc = rng.choice(t) + rng.uniform(-D / 4, D / 4)
            if (np.abs(t - tc) <= D / 2).sum() >= min_pts:
                break
        for k in np.nonzero(np.abs(t - tc) <= D / 2)[0]:
            if not np.isfinite(ph['offsets'][k, 0]):
                continue
            x, y = ph['x'][i] + ph['offsets'][k, 0], ph['y'][i] + ph['offsets'][k, 1]
            ix, iy, ins = psfphot._stamps(np.array([x]), np.array([y]), psf.half, data.shape[1:])
            val = psf((ix - x).ravel(), (iy - y).ravel()) * ins.ravel()
            np.subtract.at(data[k], (iy.ravel(), ix.ravel()), dep * ph['Fmed'][i] * val)
        inj.append(dict(i=int(i), tc=float(tc), D=float(D * 24), dep=float(dep)))
    z2 = dict(z)
    z2['data'] = data.astype(np.float32)
    return z2, inj


def summarise(ev, n_lc, thr_list=(7, 8, 10, 12, 15)):
    out = {}
    for kind in ('single', 'periodic'):
        rows = []
        for th in thr_list:
            r = sum(1 for e in ev if e['kind'] == kind and not e['flip'] and e['snr'] >= th and not [x for x in e['fails'] if x != 'snr'])
            f = sum(1 for e in ev if e['kind'] == kind and e['flip'] and e['snr'] >= th and not [x for x in e['fails'] if x != 'snr'])
            rr = sum(1 for e in ev if e['kind'] == kind and not e['flip'] and e['snr'] >= th)
            ff = sum(1 for e in ev if e['kind'] == kind and e['flip'] and e['snr'] >= th)
            rows.append(dict(thr=th, raw_real=rr, raw_flipped=ff, vetted_real=r, vetted_flipped=f))
        out[kind] = rows
        fails = {}
        for e in ev:
            if e['kind'] == kind and e['snr'] >= thr_list[0]:
                for x in e['fails']:
                    k = ('flip_' if e['flip'] else 'real_') + x
                    fails[k] = fails.get(k, 0) + 1
        out[kind + '_fail_counts'] = fails
    out['n_lc'] = int(n_lc)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('series')
    ap.add_argument('out')
    ap.add_argument('--inject', type=int, default=0)
    ap.add_argument('--thr', type=float, default=7.0)
    ap.add_argument('--cad-min', type=float, default=None)
    ap.add_argument('--durs', default='0.5,1,2,4')
    ap.add_argument('--pmin', type=float, default=0.5)
    ap.add_argument('--pmax', type=float, default=40.0)
    ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--inj-durs', default=None, help='injected durations (h); default --durs')
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    z = dict(np.load(a.series))
    durs = [float(x) for x in a.durs.split(',')]
    t = z['t_bjd']
    cad_min = a.cad_min or float(np.median(np.diff(np.sort(t)))) * 1440
    bursty = np.median(np.diff(np.sort(t))) * 3 < np.mean(np.diff(np.sort(t)))
    if bursty:
        S.MIN_COVER = 0.0  # commissioning bursts: coverage by point count only
    span = t.max() - t.min()
    pmax = a.pmax if span >= 2 * a.pmin else None
    print('frames', len(t), 'span_d %.3f' % span, 'cad_min %.3f' % cad_min, 'bursty', bool(bursty), 'fold', pmax is not None,
          'backend', S.backend(), flush=True)
    cache = os.path.join(a.out, 'phot.npz')  # PRIVATE (star positions); reused on reruns
    if os.path.exists(cache):
        ph = dict(np.load(cache))
    else:
        ph = psfphot.run(z)
        np.savez(cache, **ph)
    # series much shorter than the detrending window: only a constant level per star (a fitted line would
    # absorb hour-long dips in a 5-h commissioning series)
    line = not (span < 4 * max(durs) / 24)
    tt, cl, use, betas = photometry_to_lcs(ph, cad_min, line)
    print('stars', len(ph['x']), 'searched', int(use.sum()), flush=True)
    res = search_all(tt, cl, use, betas, durs, cad_min, a.pmin, pmax)
    ev = vet_all(tt, cl, use, betas, res, ph, durs, cad_min, a.thr)
    summ = summarise(ev, use.sum())
    # precision by flux quantile (aggregate)
    Fm, rms = ph['Fmed'][use], cl['rms'][use]
    q = np.nanpercentile(Fm, [0, 25, 50, 75, 90, 99, 100])
    summ['precision'] = [dict(flux_lo=float(lo), flux_hi=float(hi), n=int(((Fm >= lo) & (Fm < hi)).sum()),
                              rms_ppm=float(np.nanmedian(rms[(Fm >= lo) & (Fm < hi)]) * 1e6),
                              formal_over_empirical=float(np.nanmedian(cl['formal_over_empirical'][use][(Fm >= lo) & (Fm < hi)])))
                         for lo, hi in zip(q[:-1], q[1:])]
    summ.update(n_frames=int(len(t)), span_d=float(span), cad_min=cad_min, bursty=bool(bursty), backend=S.backend(),
                n_stars=int(len(ph['x'])), n_psf_stars=int(ph['n_psf_stars']))
    if a.inject:
        rng = np.random.default_rng(a.seed)
        cand = np.nonzero(use)[0]
        # well-separated hosts (> 8 px apart) so injected dips do not overlap
        chosen = []
        for i in rng.permutation(cand):
            if all(np.hypot(ph['x'][i] - ph['x'][j], ph['y'][i] - ph['y'][j]) > 8 for j in chosen):
                chosen.append(i)
            if len(chosen) >= a.inject:
                break
        chosen = np.array(chosen)
        # depths spread around each star's 1-hour detection limit
        lim = cl['rms'][chosen] / np.sqrt(np.maximum(1, 60 / cad_min / (3 if bursty else 1)))
        depths = np.clip(lim * rng.uniform(2, 25, len(chosen)), 1e-4, 0.2)
        idurs = [float(x) for x in a.inj_durs.split(',')] if a.inj_durs else durs
        z2, inj = inject_pixels(z, ph, chosen, rng, idurs, depths)
        ph2 = psfphot.run(z2, star_xy=(ph['x'], ph['y']))
        ph2['saturated'] = ph['saturated']
        tt2, cl2, use2, _ = photometry_to_lcs(ph2, cad_min, line)
        rows = []
        for r in inj:
            i = r['i']
            if not use2[i]:
                continue
            model = 1 - r['dep'] * (np.abs(tt2 - r['tc']) <= r['D'] / 48)
            # the noise-free model goes through the same per-star normalisation / detrending as the data, so the
            # expected SNR includes what the baseline fit absorbs (short series, long transits)
            model = model / LC.detrend(tt2, model / np.nanmedian(model), line=line) / np.nanmedian(model)
            exp, _ = S.mes_at(tt2, model, cl['sig'][i], betas[i], None, r['tc'], r['D'], cad_min)
            got = S.search_star(tt2, cl2['f'][i], cl2['sig'][i], betas[i], durs, cad_min, a.pmin, None)
            hit = bool(got['ses'] >= a.thr and abs(got['ses_t0'] - r['tc']) <= max(r['D'], got['ses_D']) / 48)
            meas, _ = S.mes_at(tt2, cl2['f'][i], cl['sig'][i], betas[i], None, r['tc'], r['D'], cad_min)
            rows.append(dict(exp=exp, meas=meas, hit=hit, dep=r['dep'], D=r['D'], rms=float(cl['rms'][i])))
        bins = [(0, 4), (4, 7), (7, 10), (10, 15), (15, 25), (25, 1e9)]
        rows = [r for r in rows if r['exp'] > 0]  # windows the search cannot score (no box with >= 3 points)
        ex = np.array([r['exp'] for r in rows])
        me = np.array([r['meas'] for r in rows])
        hit = np.array([r['hit'] for r in rows])
        summ['injection'] = dict(n=len(rows), thr=a.thr,
                                 by_expected_snr=[dict(lo=lo, hi=hi, n=int(((ex >= lo) & (ex < hi)).sum()),
                                                       recovered=float(hit[(ex >= lo) & (ex < hi)].mean()) if ((ex >= lo) & (ex < hi)).any() else None,
                                                       median_meas_over_exp=float(np.median(me[(ex >= lo) & (ex < hi)] / ex[(ex >= lo) & (ex < hi)])) if ((ex >= lo) & (ex < hi)).any() else None)
                                                  for lo, hi in bins])
        json.dump(rows, open(os.path.join(a.out, 'injections.json'), 'w'), indent=1)
    json.dump(summ, open(os.path.join(a.out, 'summary.json'), 'w'), indent=1, default=float)
    # PRIVATE star-level outputs
    for e in ev:
        e['x'], e['y'] = float(ph['x'][e['i']]), float(ph['y'][e['i']])
    json.dump(ev, open(os.path.join(a.out, 'events.json'), 'w'), indent=1, default=float)
    np.savez_compressed(os.path.join(a.out, 'lcs.npz'), t=tt, f=cl['f'].astype(np.float32), sig=cl['sig'].astype(np.float32),
                        x=ph['x'], y=ph['y'], Fmed=ph['Fmed'], use=use)
    print(json.dumps({k: v for k, v in summ.items() if k != 'precision'}, indent=1, default=float))
    for p in summ['precision']:
        print('prec', p)


if __name__ == '__main__':
    main()
