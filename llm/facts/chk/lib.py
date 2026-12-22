"""Helpers for the diagnosis: per-exposure observations, fits, scoring against the published velocities of the same frames."""
import json, os, pickle, sys
import numpy as np
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from iodc import harness, pipeline, core, data, combine, evaluate, published
CL = 299792458.0
_idx = json.load(open(ROOT + '/work/ext_index.json')) if os.path.exists(ROOT + '/work/ext_index.json') else {}
_obs = {}


def exposures(star):
    """Single exposures (not co-adds) with the published velocity of each frame."""
    if star not in _obs:
        r = published.rvs('HD' + star); pub = {k.replace('.fits', ''): v for k, v in zip(r['koaid'], r['rvcor'])}
        O = []
        for d in _idx[star]:
            o = data.Obs(d['path']); o.id = d['id']; o.night = d['id'].split('.')[1]; o.truth = pub.get(d['id'], np.nan); O.append(o)
        _obs[star] = O
    return _obs[star]


def fit(star, obs, tem=None, vguess=None, **opt):
    tem = tem or harness.template(star); F = pipeline.Fitter(harness.atlas(), tem, nthreads=opt.pop('nthreads', 1), **opt)
    return [F(o) for o in obs]


def night_stats(d, nights):
    """rms of d about its mean; rms within nights (per exposure); rms of the night means."""
    ok = np.isfinite(d); d = d - d[ok].mean(); un = sorted(set(np.array(nights)[ok])); nm = []; w = []
    for n in un:
        m = ok & (np.array(nights) == n); nm.append(d[m].mean())
        if m.sum() > 1: w += list((d[m] - d[m].mean()) * np.sqrt(m.sum() / (m.sum() - 1.0)))
    return float(np.std(d[ok])), float(np.sqrt(np.mean(np.square(w)))) if w else np.nan, float(np.std(nm)), len(un)


def score(star, obs, R, tem=None, good=None, comb=None, V=None):
    tem = tem or harness.template(star)
    V = np.array([r['vel'] - r['dv'] for r in R]) if V is None else V; dv = np.array([r['dv'] for r in R])
    rv, err, off, sig, W = combine.chunk_series(V, None, good=good, **(comb or {}))
    jd = np.array([o.jd for o in obs]); bc, bjd = combine.bary(jd, rv + dv, tem.voff, combine.load_stars()[star])
    tr = np.array([o.truth for o in obs]); nights = [o.night for o in obs]
    s = evaluate.score(bc, tr); a, w, n, nn = night_stats(bc - tr, nights)
    s.update(all=a, within=w, nightly=n, nnights=nn, rv=bc, truth=tr, err=err, V=V, off=off, sig=sig, W=W, bjd=bjd, med_err=float(np.median(err)),
             sigchunk=float(np.nanmedian(sig)), nights=nights, chi=float(np.nanmedian([np.nanmedian(np.sqrt(r['chi2'] / r['nused']) / r['med']) for r in R])))
    return s


def line(star, s):
    x = f"{star:6s} n={s['n']:3d} diff: all {s['all']:5.2f} within-night {s['within']:5.2f} night-means {s['nightly']:5.2f} | formal {s['med_err']:4.2f} chunk-sig {s['sigchunk']:4.0f} resid {100 * s['chi']:.2f}%"
    if star == '75732': x += f" | slope {s['slope']:.3f}+-{s['slope_err']:.3f}"
    return x
