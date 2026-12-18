#!/usr/bin/env python3
"""Second-opinion vetter: a gradient-boosted classifier trained on DR25 dispositions.

Training rows are DR25 KOIs with a cumulative-table disposition of CONFIRMED (label 1) or FALSE POSITIVE (label 0)
(data/lists/dr25_labeled_tces.csv), vetted at their DR25 ephemerides with vet_periodic.py v2.4 (main-run mode,
--min-events 3 --known DR25 KOIs) and folded with fold_views.py. Features: the vetter's numeric diagnostics, a few
ratios of them, and the folded views normalised by the measured depth (local, secondary, odd-even difference,
global). The model is scikit-learn's HistGradientBoostingClassifier (no external model code or weights).

  train   python3 second_vetter.py train --metrics M.csv --views V.csv --labels L.csv --model model.pkl
          [--exclude-koi K04024.01] [--kb-safe] [--multiplicity]
          No DR25 catalogue multiplicity (n_other, n_masked_other) is used unless --multiplicity (ablation): the
          metrics and views should be made WITHOUT --known, so no catalogue signal is masked or counted.
          Stars are split 80/20 by KIC (no star in both sets). Isotonic calibration is fitted on out-of-fold
          predictions of the training stars (5 group folds) for the test report. The saved scoring model is 5
          group-fold models on all labelled rows, calibrated on their out-of-fold predictions. Prints AUC, accuracy at 0.5, Brier score, the same
          for SNR < 20 rows, and the v2.4 pass/fail accuracy on the same test rows.
  score   python3 second_vetter.py score --metrics M.csv --views V.csv --model model.pkl --out scores.csv
          Each row is scored only by the group-fold models whose training stars exclude its star (out-of-fold; the
          count is in n_models). Writes kic, period_d, p_planet (calibrated), v24_pass, and a 'disagree' column
          (v24 pass but p<0.5, or v24 fail but p>=0.5).

Rows are joined on (kic, rounded period) between the metrics and views files. Missing values are left as NaN
(the model handles them).
"""
import argparse, pickle, sys
import numpy as np
import pandas as pd

DIAG = ['period_d', 'duration_h', 'crowdsap', 'n_tr', 'depth_ppm', 'snr', 'chi2_p',
        'chi2_p_drop1', 'null_chi2red', 'chi2_p_cal', 'n_clip', 'chi2_p_clip', 'max_frac', 'snr_clip', 'odd_even_sig',
        'sec_sig', 'sec_depth_ppm', 'sec_phase', 'sap_ratio', 'crowd_intr', 'wing_frac', 'wing_sig', 'shape', 'cen_sig',
        'cen_offset_pix', 'cen_sig_det', 'cen_offset_pix_det', 'cen_shift_sig', 'cen_offset_err_arcsec', 'cen_sig_raw',
        'half_z', 'half_z_all', 'season_p', 'season_p_all', 'season_minfrac', 'ph05_n', 'ph05_snr', 'ph05_frac',
        'ph05_share']
# DR25 catalogue multiplicity (how many other KOIs the star has): a post-hoc catalogue fact that a blind search does not
# have, and a label shortcut (n_other alone has AUC 0.74 on the DR25 labels). Only for the ablation (--multiplicity).
MULT = ['n_other', 'n_masked_other']
# diagnostics that mean something different on KBonus PSF light curves (the SAP aperture is the bright neighbour)
KB_UNSAFE = ['sap_ratio', 'crowd_intr', 'crowdsap']


def key(df):
    return df['kic'].astype(int).astype(str) + '_' + df['period_d'].astype(float).round(5).astype(str)


def unique_by_key(df, what):
    """rows keyed by key(); keys that collide (two signals on one star within 1e-5 d) are dropped, not guessed"""
    df = df.copy(); df['_k'] = key(df)
    dup = df['_k'].duplicated(keep=False)
    if dup.any():
        print(f'{what}: {dup.sum()} rows with colliding kic+period keys dropped', file=sys.stderr)
    return df[~dup]


def passed(m):
    return pd.to_numeric(m['pass'], errors='coerce').eq(1).to_numpy()


def features(m, v, kb_safe=False, multiplicity=False):
    """feature matrix (DataFrame) for metrics rows m joined with view rows v"""
    m = m.copy(); m['_k'] = key(m)
    X = pd.DataFrame(index=m.index)
    for c in DIAG + (MULT if multiplicity else []):
        if kb_safe and (c in KB_UNSAFE or c not in m):   # absent columns (e.g. centroid) would be all-NaN and break binning
            continue
        X[c] = pd.to_numeric(m[c], errors='coerce') if c in m else np.nan
    X['log_period'] = np.log10(X['period_d'])
    X['duty'] = X['duration_h'] / 24.0 / X['period_d']
    X['sec_ratio'] = X['sec_depth_ppm'] / X['depth_ppm']
    if not kb_safe:
        X['sap_over_crowd'] = X['sap_ratio'] / X['crowd_intr'].fillna(X['crowdsap'])
    if v is not None:
        v = unique_by_key(v, 'views').set_index('_k')
        vv = v.reindex(m['_k'])
        d = pd.to_numeric(vv['depth_local'], errors='coerce').to_numpy()
        d = np.abs(np.where(np.abs(d) > 0, d, np.nan))   # a negative 'depth' (no dip) must not flip the views
        def block(prefix):
            cols = [c for c in v.columns if c.startswith(prefix)]
            return vv[cols].apply(pd.to_numeric, errors='coerce').to_numpy() / d[:, None]
        loc, sec = block('v_local_'), block('v_sec_')
        odd, even = block('v_odd_'), block('v_even_')
        glob = block('v_global_')
        for name, arr in (('loc', loc), ('sec', sec), ('oe', odd - even), ('glob', glob)):
            for i in range(arr.shape[1]):
                X[f'{name}{i}'] = arr[:, i]
        X['depth_local_ratio'] = d * 1e6 / X['depth_ppm']
    return X.replace([np.inf, -np.inf], np.nan)


def load(metrics, views):
    m = pd.read_csv(metrics, low_memory=False)
    v = pd.read_csv(views, low_memory=False) if views else None
    return m, v


def train(a):
    from sklearn.ensemble import HistGradientBoostingClassifier
    from sklearn.isotonic import IsotonicRegression
    from sklearn.metrics import roc_auc_score, accuracy_score, brier_score_loss
    from sklearn.model_selection import GroupKFold, GroupShuffleSplit
    m, v = load(a.metrics, a.views)
    if a.labels:                     # vet_periodic's metrics do not carry the input's extra columns: join them back
        lab = unique_by_key(pd.read_csv(a.labels), 'labels')
        m = unique_by_key(m, 'metrics')
        m = m.drop(columns=[c for c in ('koi', 'disposition') if c in m]).merge(
            lab[['_k', 'koi', 'disposition']], on='_k', how='inner').drop(columns='_k')
    m = m[m['disposition'].isin(['CONFIRMED', 'FALSE POSITIVE'])].copy()
    if a.exclude_koi:
        m = m[~m['koi'].isin(a.exclude_koi)]
    if 'fails' in m:
        m = m[m['fails'].astype(str) != 'no-data']
    m = m.reset_index(drop=True)
    y = (m['disposition'] == 'CONFIRMED').astype(int).to_numpy()
    X = features(m, v, a.kb_safe, a.multiplicity)
    groups = m['kic'].astype(int).to_numpy()
    tr, te = next(GroupShuffleSplit(1, test_size=0.2, random_state=a.seed).split(X, y, groups))
    mk = lambda: HistGradientBoostingClassifier(max_iter=400, learning_rate=0.05, max_leaf_nodes=31,
                                                l2_regularization=1.0, random_state=a.seed)
    oof = np.full(len(tr), np.nan)
    for f_tr, f_va in GroupKFold(5).split(X.iloc[tr], y[tr], groups[tr]):
        clf = mk().fit(X.iloc[tr[f_tr]], y[tr[f_tr]])
        oof[f_va] = clf.predict_proba(X.iloc[tr[f_va]])[:, 1]
    iso = IsotonicRegression(out_of_bounds='clip', y_min=0, y_max=1).fit(oof, y[tr])
    clf = mk().fit(X.iloc[tr], y[tr])
    p = iso.predict(clf.predict_proba(X.iloc[te])[:, 1])
    snr = pd.to_numeric(m['snr'], errors='coerce').to_numpy()[te]
    v24 = passed(m)[te]
    def rep(tag, s):
        if s.sum() < 10 or len(np.unique(y[te][s])) < 2:
            print(f'{tag}: too few rows ({s.sum()})'); return
        print(f'{tag}: n={s.sum()} (planets {y[te][s].sum()}) AUC={roc_auc_score(y[te][s], p[s]):.3f} '
              f'acc={accuracy_score(y[te][s], p[s] >= 0.5):.3f} brier={brier_score_loss(y[te][s], p[s]):.3f} '
              f'v2.4 acc={accuracy_score(y[te][s], v24[s]):.3f}')
    print(f'train rows {len(tr)} ({y[tr].sum()} planets), test rows {len(te)} ({y[te].sum()} planets), '
          f'{X.shape[1]} features, kb_safe={a.kb_safe}')
    rep('test all', np.ones(len(te), bool))
    rep('test snr<20', snr < 20)
    rep('test snr<12', snr < 12)
    # calibration table: predicted vs observed planet fraction in 5 bins
    bins = np.clip((p * 5).astype(int), 0, 4)
    for b in range(5):
        s = bins == b
        if s.any():
            print(f'  calib p in [{b/5:.1f},{(b+1)/5:.1f}): n={s.sum()} mean p={p[s].mean():.2f} planet frac={y[te][s].mean():.2f}')
    # scoring model: 5 group-fold models on all labelled rows; their out-of-fold predictions calibrate the mean
    # of the 5 (each model only scores stars it did not see during the out-of-fold fit)
    models, train_kics, oof_all = [], [], np.full(len(y), np.nan)
    for f_tr, f_va in GroupKFold(5).split(X, y, groups):
        clf = mk().fit(X.iloc[f_tr], y[f_tr]); models.append(clf)
        train_kics.append(sorted(set(groups[f_tr].tolist())))      # stars this model was fitted on (score() excludes them)
        oof_all[f_va] = clf.predict_proba(X.iloc[f_va])[:, 1]
    iso_all = IsotonicRegression(out_of_bounds='clip', y_min=0, y_max=1).fit(oof_all, y)
    print(f'all-rows out-of-fold AUC={roc_auc_score(y, oof_all):.3f} (calibration for scoring)')
    if 'n_other' in m:
        print(f"reference: n_other alone, AUC={roc_auc_score(y, pd.to_numeric(m['n_other'], errors='coerce').fillna(0)):.3f}")
    pickle.dump(dict(models=models, train_kics=train_kics, iso=iso_all, cols=list(X.columns), kb_safe=a.kb_safe,
                     multiplicity=a.multiplicity), open(a.model, 'wb'))
    print('saved', a.model)


def oof_score(b, X, kics):
    """calibrated planet probability for each row using only the group-fold models whose training stars exclude the
    row's star (each fitted on the stars of the other 4 folds); a star outside the labelled set uses all 5. Asserts that
    no model that saw the star contributes. Each model's prediction is calibrated on its own before averaging (the
    isotonic map was fitted on single-model out-of-fold predictions)."""
    tk = [set(t) for t in b['train_kics']]
    raw = np.stack([mdl.predict_proba(X)[:, 1] for mdl in b['models']])        # (models, rows)
    use = np.array([[k not in tk[i] for k in kics] for i in range(len(tk))])   # (models, rows)
    assert use.any(axis=0).all(), 'a row has no model that excludes its star'
    for i in range(len(tk)):
        assert not any(k in tk[i] for k in kics[use[i]]), 'a model that trained on the star is used'
    cal = b['iso'].predict(raw.ravel()).reshape(raw.shape)
    return (cal * use).sum(axis=0) / use.sum(axis=0), use.sum(axis=0)


def score(a):
    m, v = load(a.metrics, a.views)
    b = pickle.load(open(a.model, 'rb'))
    X = features(m, v, b['kb_safe'], b.get('multiplicity', False)).reindex(columns=b['cols'])
    p, n_used = oof_score(b, X, m['kic'].astype(int).to_numpy())
    out = pd.DataFrame({'kic': m['kic'], 'period_d': m['period_d'], 'p_planet': np.round(p, 3), 'n_models': n_used})
    if 'pass' in m:
        out['v24_pass'] = passed(m).astype(int)
        out['disagree'] = np.where((out.v24_pass == 1) & (p < 0.5), 'v24-pass-model-fp',
                                   np.where((out.v24_pass == 0) & (p >= 0.5), 'v24-fail-model-planet', ''))
    for c in ('koi', 'disposition', 'fails', 'warn', 'snr', 'depth_ppm'):
        if c in m:
            out[c] = m[c]
    out.to_csv(a.out, index=False)
    print(f'scored {len(out)} rows -> {a.out}')


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    sub = ap.add_subparsers(dest='cmd', required=True)
    for name in ('train', 'score'):
        s = sub.add_parser(name)
        s.add_argument('--metrics', required=True)
        s.add_argument('--views', default='')
        s.add_argument('--model', required=True)
        if name == 'train':
            s.add_argument('--labels', default='', help='CSV with kic, period_d, koi, disposition (joined on kic + period)')
            s.add_argument('--exclude-koi', nargs='*', default=[])
            s.add_argument('--multiplicity', action='store_true',
                           help='ablation only: add the DR25 catalogue multiplicity features n_other, n_masked_other')
            s.add_argument('--kb-safe', action='store_true', help='drop SAP/crowding diagnostics (for KBonus rows)')
            s.add_argument('--seed', type=int, default=20261217)
        else:
            s.add_argument('--out', required=True)
    a = ap.parse_args()
    train(a) if a.cmd == 'train' else score(a)


if __name__ == '__main__':
    sys.exit(main())
