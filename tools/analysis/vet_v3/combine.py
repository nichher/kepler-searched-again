#!/usr/bin/env python3
"""Vetter v3 prototype: calibrated, monotone combination of physical features into one noise score.

score = P(planet-like | features) from a logistic model whose every coefficient is sign-constrained: each feature can only
push the score in its physically expected direction (more MES never hurts, a larger share of the signal in one event never
helps, ...). Features are fixed, clipped transforms of vet_periodic metrics and events.py features (FEATURES below), so the
model is a few dozen numbers in a JSON file and needs only numpy to apply.

  fit(rows, y, w)            -> model dict           (rows: list of dicts or DataFrame-like with the raw columns)
  fit_gb(rows, y, w)         -> the same constraints with gradient-boosted trees (interactions allowed; needs scikit-learn)
  predict(model, rows)       -> probabilities
  cv_scores(rows, y, groups) -> out-of-fold probabilities, folds split by star
  v3_verdict(row, model, thr)-> (passes, reasons): the astrophysical v2.6.2 tests stay as hard vetoes; the noise-type tests
                                are replaced (mode 'full') or supplemented (mode 'gate') by score >= thr
CLI: combine.py apply MODEL.json METRICS.csv [--thr T] [--mode gate|full]   (prints rid/kic, score, verdict)
"""
import json, math, sys
import numpy as np
from scipy.optimize import minimize

# name, column, transform, lo, hi, sign (+1: larger -> more planet-like, -1: larger -> less)
FEATURES = [
    # vet_periodic metrics
    ('snr',          'snr',            'log', 3.0, 30.0, +1),
    ('snr_clip',     'snr_clip',       'log', 3.0, 30.0, +1),
    ('n_tr',         'n_tr',           'log', 3.0, 100.0, +1),
    ('max_frac',     'max_frac',       'lin', 0.0, 0.7, -1),
    ('chi2_p_clip',  'chi2_p_clip',    'log', 1e-6, 1.0, +1),
    ('null_chi2red', 'null_chi2red',   'log', 1.0, 10.0, -1),
    ('wing_frac',    'wing_frac',      'lin', 0.0, 1.0, -1),
    ('wing_sig',     'wing_sig',       'lin', 0.0, 15.0, -1),
    ('season_minfrac', 'season_minfrac', 'lin', 0.0, 0.8, +1),
    ('half_z',       'half_z',         'lin', 0.0, 6.0, -1),
    ('ph05_frac',    'ph05_frac',      'lin', 0.0, 1.0, -1),
    ('dur_excess',   'dur_ratio_c',    'log', 1.0, 4.0, -1),     # duration / central circular transit at the star's catalogue density (add_derived)
    ('dur_ratio_lo', 'dur_ratio',      'log', 1.0, 3.0, -1),     # v2.6.3: duration / longest allowed transit (2-sigma low density, e = 0.2)
    # events.py: search-stage statistics
    ('mes',          'e_mes',          'log', 3.0, 30.0, +1),
    ('mes_drop1',    'e_mes_drop1',    'log', 2.0, 30.0, +1),
    ('ses_max_frac', 'e_ses_max_frac', 'lin', 0.2, 1.2, -1),
    ('chi2t_red',    'e_chi2t_red',    'log', 1.0, 10.0, -1),
    ('gof_red',      'e_gof_red',      'log', 1.0, 5.0, -1),
    ('robust_ratio', 'e_robust_ratio', 'lin', 0.0, 1.0, +1),
    # non-Gaussian SES
    ('cmes',         'e_cmes',         'log', 3.0, 30.0, +1),
    ('cmes_drop1',   'e_cmes_drop1',   'log', 2.0, 30.0, +1),
    ('cmes_ratio',   'e_cmes_ratio',   'lin', 0.4, 1.0, +1),
    ('ses_kurt',     'e_ses_kurt',     'lin', 0.0, 6.0, -1),
    ('mes_phase_z',  'e_mes_phase_z',  'log', 2.0, 30.0, +1),
    ('mes_nullmax',  'e_mes_nullmax_ratio', 'log', 0.5, 4.0, +1),
    ('mes_absmin',   'e_mes_absmin_ratio',  'log', 0.5, 4.0, +1),
    # per-event shapes
    ('ms_dbic_w',    'e_ms_dbic_w',    'lin', -20.0, 20.0, +1),
    ('ms_art_share', 'e_ms_art_share', 'lin', 0.0, 1.0, -1),
    ('mes_clean',    'e_mes_clean',    'log', 2.0, 30.0, +1),
    # instrument
    ('flag_share',   'e_flag_share',   'lin', 0.0, 1.0, -1),
    ('gap_share',    'e_gap_share',    'lin', 0.0, 1.0, -1),
    ('p_year',       'e_p_year_frac',  'lin', 0.0, 0.03, +1),
]
# v2.6.2 fail reasons that describe noise / systematics (the score takes over in mode 'full'); every other reason is astrophysical
NOISE_FAILS = {'snr', 'snr-clipped', 'one-event', 'few-transits', 'inconsistent-depths', 'half-mission', 'seasonal',
               'wide-dip-strong', 'antiphase', 'half-period'}


def dur_ratio_c(period_d, duration_h, dens_rho):
    """duration over the central (b = 0), circular transit duration for a star of mean density dens_rho (g/cm3):
    13 h (P / 1 yr)^(1/3) (rho / rho_sun)^(-1/3). NaN where the density is missing."""
    P = np.asarray(period_d, float); d = np.asarray(duration_h, float); rho = np.asarray(dens_rho, float) / 1.408
    with np.errstate(invalid='ignore', divide='ignore'):
        return np.where(np.isfinite(rho) & (rho > 0), d / (13.0 * (P / 365.25) ** (1 / 3) * rho ** (-1 / 3)), np.nan)


def _col(rows, c):
    if c == 'dur_ratio_c' and not (hasattr(rows, 'columns') and c in rows.columns) and not (len(rows) and not hasattr(rows, 'columns') and c in rows[0]):
        return dur_ratio_c(_col(rows, 'period_d'), _col(rows, 'duration_h'), _col(rows, 'dens_rho'))
    if hasattr(rows, 'columns'):
        if c not in rows.columns:
            return np.full(len(rows), np.nan)
        return np.asarray(rows[c], float)
    out = np.full(len(rows), np.nan)
    for i, r in enumerate(rows):
        try:
            v = r.get(c, '')
            out[i] = float(v) if v not in ('', None) else np.nan
        except (TypeError, ValueError):
            pass
    return out


def transform(rows, feats=None):
    """raw columns -> matrix in [-1, 1] (NaN kept); column j is feature feats[j]"""
    feats = feats or [f[0] for f in FEATURES]
    spec = {f[0]: f for f in FEATURES}
    X = np.full((len(rows), len(feats)), np.nan)
    for j, nm in enumerate(feats):
        _, c, kind, lo, hi, _ = spec[nm]
        v = _col(rows, c)
        with np.errstate(invalid='ignore', divide='ignore'):
            if kind == 'log':
                v = np.log(np.clip(v, lo, hi)); a, b = math.log(lo), math.log(hi)
            else:
                v = np.clip(v, lo, hi); a, b = lo, hi
        X[:, j] = (v - 0.5 * (a + b)) / (0.5 * (b - a))
    return X


def fit(rows, y, w=None, feats=None, l2=1.0, impute=None):
    """sign-constrained, L2-penalised logistic regression (L-BFGS-B with bounds). Missing values take the median of the
    positive class (a test that could not be run neither helps nor hurts relative to a typical planet)."""
    feats = feats or [f[0] for f in FEATURES]
    spec = {f[0]: f for f in FEATURES}
    y = np.asarray(y, float); w = np.ones(y.size) if w is None else np.asarray(w, float)
    X = transform(rows, feats)
    keep = [j for j in range(X.shape[1]) if np.isfinite(X[:, j]).sum() >= 20]
    feats = [feats[j] for j in keep]; X = X[:, keep]
    if impute is None:
        impute = [float(np.nanmedian(X[y == 1, j])) if np.isfinite(X[y == 1, j]).any() else 0.0 for j in range(X.shape[1])]
    X = np.where(np.isfinite(X), X, np.asarray(impute)[None, :])
    sgn = np.array([spec[f][5] for f in feats], float)
    Xs = X * sgn[None, :]                              # all coefficients >= 0 in this frame
    wn = w / w.sum()

    def nll(p):
        z = p[0] + Xs @ p[1:]
        ll = np.logaddexp(0, -z) * y + np.logaddexp(0, z) * (1 - y)
        g = (1 / (1 + np.exp(-z)) - y) * wn
        return float(np.sum(wn * ll) + 0.5 * l2 * np.sum(p[1:] ** 2) / y.size), np.r_[g.sum(), Xs.T @ g + l2 * p[1:] / y.size]

    p0 = np.zeros(X.shape[1] + 1)
    r = minimize(nll, p0, jac=True, method='L-BFGS-B', bounds=[(None, None)] + [(0, None)] * X.shape[1], options=dict(maxiter=2000))
    return dict(version='v3-proto', feats=feats, intercept=float(r.x[0]), coef=[float(c * s) for c, s in zip(r.x[1:], sgn)],
                impute=[float(v) for v in impute], l2=l2)


# feature set chosen on out-of-fold data (docs/vetter_v3.md): v2.6.x metrics + density + non-Gaussian SES + per-event shapes + instrument
FEATS_V3 = ['snr', 'snr_clip', 'n_tr', 'max_frac', 'chi2_p_clip', 'null_chi2red', 'wing_frac', 'wing_sig', 'season_minfrac', 'half_z',
            'ph05_frac', 'dur_excess', 'dur_ratio_lo', 'cmes', 'cmes_drop1', 'ses_kurt', 'mes_phase_z', 'mes_nullmax', 'mes_absmin',
            'ms_dbic_w', 'ms_art_share', 'mes_clean', 'flag_share', 'gap_share', 'p_year']


def fit_gb(rows, y, w=None, feats=None, seed=0):
    """monotone-constrained gradient-boosted trees (scikit-learn HistGradientBoostingClassifier, monotonic_cst = each
    feature's sign in FEATURES): the same physical direction constraints as fit(), but interactions are allowed (e.g. a
    large artefact share matters more with few events). Missing values are handled by the trees. Needs scikit-learn; the
    model is kept as a Python object (save with joblib), not JSON."""
    from sklearn.ensemble import HistGradientBoostingClassifier
    feats = feats or FEATS_V3
    spec = {f[0]: f for f in FEATURES}
    y = np.asarray(y, float); w = np.ones(y.size) if w is None else np.asarray(w, float)
    est = HistGradientBoostingClassifier(monotonic_cst=[spec[f][5] for f in feats], max_depth=3, max_iter=150, learning_rate=0.06,
                                         l2_regularization=1.0, min_samples_leaf=10, random_state=seed)
    est.fit(transform(rows, feats), y, sample_weight=w * y.size / w.sum())
    return dict(version='v3-proto', kind='gb', feats=list(feats), est=est)


def predict(model, rows):
    if model.get('kind') == 'gb':
        return model['est'].predict_proba(transform(rows, model['feats']))[:, 1]
    X = transform(rows, model['feats'])
    X = np.where(np.isfinite(X), X, np.asarray(model['impute'])[None, :])
    return 1 / (1 + np.exp(-(model['intercept'] + X @ np.asarray(model['coef']))))


def export_gb_json(model, path=None):
    """Export a fit_gb model to plain JSON (trees as parallel arrays) so the vetter can score with numpy only."""
    est = model['est']
    trees = []
    for it in est._predictors:
        nd = it[0].nodes
        trees.append(dict(feature=[int(x) for x in nd['feature_idx']], thr=[float(x) for x in nd['num_threshold']],
                          left=[int(x) for x in nd['left']], right=[int(x) for x in nd['right']],
                          miss_left=[bool(x) for x in nd['missing_go_to_left']], leaf=[bool(x) for x in nd['is_leaf']],
                          value=[float(x) for x in nd['value']]))
    out = dict(version=model.get('version', 'v3.1'), kind='gb-json', feats=list(model['feats']),
               baseline=float(np.ravel(est._baseline_prediction)[0]), trees=trees, thr=model.get('thr'), mode=model.get('mode', 'gate'))
    if path:
        with open(path, 'w') as fh:
            json.dump(out, fh, separators=(',', ':'))
    return out


def predict_gb_json(model, rows):
    """numpy-only scoring of a model exported by export_gb_json (same probabilities as sklearn's predict_proba)."""
    X = transform(rows, model['feats'])
    raw = np.full(len(X), model['baseline'])
    for t in model['trees']:
        feat = np.asarray(t['feature']); thr = np.asarray(t['thr']); left = np.asarray(t['left']); right = np.asarray(t['right'])
        ml = np.asarray(t['miss_left'], bool); leaf = np.asarray(t['leaf'], bool); val = np.asarray(t['value'])
        node = np.zeros(len(X), int)
        for _ in range(64):
            act = ~leaf[node]
            if not act.any():
                break
            idx = np.where(act)[0]; nn = node[idx]; x = X[idx, feat[nn]]
            go_left = np.where(np.isnan(x), ml[nn], x <= thr[nn])
            node[idx] = np.where(go_left, left[nn], right[nn])
        raw += val[node]
    return 1 / (1 + np.exp(-raw))


def star_folds(groups, k=5, seed=20261218):
    g = np.asarray(groups); u = np.unique(g)
    rng = np.random.RandomState(seed); rng.shuffle(u)
    fold_of = {s: i % k for i, s in enumerate(u)}
    return np.array([fold_of[s] for s in g])


def cv_scores(rows, y, groups, w=None, feats=None, l2=1.0, k=5, train_mask=None):
    """out-of-fold probabilities; every row of a star is in the same fold. train_mask: rows allowed in training (all rows
    are scored)."""
    y = np.asarray(y, float); f = star_folds(groups, k)
    w = np.ones(y.size) if w is None else np.asarray(w, float)
    tm = np.ones(y.size, bool) if train_mask is None else np.asarray(train_mask, bool)
    out = np.full(y.size, np.nan)
    take = (lambda m: rows[m]) if hasattr(rows, 'columns') else (lambda m: [r for r, q in zip(rows, m) if q])
    for i in range(k):
        tr = (f != i) & tm; te = f == i
        m = fit(take(tr), y[tr], w[tr], feats, l2)
        out[te] = predict(m, take(te))
    return out


def v3_verdict(fails, score, thr, mode='full'):
    """fails: v2.6.2 fail string. mode 'gate': v2.6.2 pass and score >= thr. mode 'full': no astrophysical v2.6.2 fail
    (secondary, centroid, odd-even, depth, SAP/PDC, ...) and score >= thr; the noise-type v2.6.2 tests are left to the score."""
    fs = set(str(fails or '').split()) - {'nan'}
    hard = fs if mode == 'gate' else fs - NOISE_FAILS
    why = sorted(hard) + ([] if score >= thr else ['v3-score'])
    return (not why), ' '.join(why)


if __name__ == '__main__':
    import argparse, csv
    ap = argparse.ArgumentParser(); ap.add_argument('cmd', choices=['apply']); ap.add_argument('model'); ap.add_argument('metrics')
    ap.add_argument('--thr', type=float); ap.add_argument('--mode', default=None)
    a = ap.parse_args()
    if a.model.endswith('.json'):
        model = json.load(open(a.model))
    else:
        import joblib; model = joblib.load(a.model)
    rows = list(csv.DictReader(open(a.metrics)))
    s = predict(model, rows)
    thr = a.thr if a.thr is not None else model.get('thr', 0.5); mode = a.mode or model.get('mode', 'full')
    w = csv.writer(sys.stdout); w.writerow(['kic', 'period_d', 'v3_score', 'v3_pass', 'v3_fails'])
    for r, v in zip(rows, s):
        p, why = v3_verdict(r.get('fails', ''), v, thr, mode)
        w.writerow([r.get('kic'), r.get('period_d'), f'{v:.4f}', int(p), why])
