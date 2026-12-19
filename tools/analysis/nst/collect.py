#!/usr/bin/env python3
"""Summarise the NST validation run (artifacts nst-shard-* of .github/workflows/nst.yml).
Usage: collect.py DIR [DIR ...]   (each holding results_shard*.json, searched recursively) -> prints tables."""
import glob, json, os, sys
import numpy as np


def ks_uniform(p):
    from scipy.stats import kstest
    p = np.asarray([x for x in p if x is not None], float)
    return (kstest(p, 'uniform').pvalue, len(p)) if len(p) else (float('nan'), 0)


def main():
    rows = []
    for d in sys.argv[1:]:
        for f in glob.glob(os.path.join(d, '**', 'results_shard*.json'), recursive=True):
            rows += json.load(open(f))
    ok = [r for r in rows if 'error' not in r]
    print(f'{len(rows)} results, {len(rows) - len(ok)} errors')
    for r in rows:
        if 'error' in r: print('  error', r['job'], r['error'][:120])
    by = lambda pre: [r for r in ok if r['job'].startswith(pre)]
    fmt = lambda x: 'n/a' if x is None else (f'{x:.2g}' if x < 0.01 else f'{x:.3f}')
    print('\n== published planets')
    for r in by('known'):
        print(f"{r['label']}: MES {r['mes']:.2f} (P {r['periodic']['P']:.3f} d, {r['periodic']['dur']} h); window NST median "
              f"{r['nst_window_quantiles']['0.5']:.2f}, 99% {r['nst_window_quantiles']['0.99']:.2f}; R {r['R']:.0f}; FAP local "
              f"{fmt(r['fap_local'])} (gev {fmt(r['fap_local_gev'])}), star {fmt(r['fap_star'])} {r['fap_star_p16_p84']}, "
              f"survey(paper) {fmt(r['fap_survey_paper'])} {r['fap_survey_paper_p16_p84']}; strata: star {fmt(r.get('fap_star_strata'))}, "
              f"survey(paper) {fmt(r.get('fap_survey_paper_strata'))}, whole-search NST median {r.get('full_nst_median_strata')}")
    for kind, title in (('flip', 'flipped detections (pass 1, robust)'), ('inj', 'injections (target MES 7-10)'),
                        ('noise', 'noise: window (local) and own strongest detection (global)')):
        R = by(kind)
        if not R: continue
        print(f'\n== {title}: {len(R)}')
        if kind == 'flip':
            # whole-search calibration: each flipped detection is its star's strongest with MES >= 7.1, so a right
            # whole-search null S gives S(MES) / S(7.1) ~ U(0, 1)
            for key, k71 in (('fap_star', 'S_R_7p1'), ('fap_star_strata', 'S_strata_7p1')):
                u = [r[key] / r[k71] for r in R if r.get(k71)]
                if u:
                    ks, n = ks_uniform(np.clip(u, 0, 1))
                    print(f'  conditional {key}/S(7.1): n {n}, median {np.median(u):.3f}, KS-uniform p {ks:.3f}, '
                          f'median S(7.1) {np.median([r[k71] for r in R if r.get(k71)]):.3f}')
            d = np.array([r['mes'] - r['search_mes'] for r in R])
            print(f'periodic window MES - search MES: median {np.median(d):+.4f}, max |d| {np.abs(d).max():.4f}, '
                  f'|d| < 0.01 for {(np.abs(d) < 0.01).sum()}/{len(d)}')
        if kind == 'inj':
            d = np.array([r['mes'] - r['inj_target_mes'] for r in R])
            print(f'measured - target MES: median {np.median(d):+.2f}, IQR {np.quantile(d, .25):+.2f}..{np.quantile(d, .75):+.2f}')
        groups = [('', R)] if kind != 'noise' else [('window', [r for r in R if r['job'].endswith('_win')]),
                                                   ('global', [r for r in R if r['job'].endswith('_glob')])]
        for g, RR in groups:
            if not RR: continue
            for key in ('fap_local', 'fap_star', 'fap_star_strata', 'fap_survey_paper', 'fap_survey_paper_strata', 'fap_survey'):
                if not all(key in r for r in RR): continue
                v = np.array([r[key] for r in RR], float)
                ks, n = ks_uniform(v)
                print(f'  {g:7s}{key:18s} n {n:3d}  median {np.median(v):.3g}  <1% {np.mean(v < .01):.2f}  <5% {np.mean(v < .05):.2f}'
                      f'  >50% {np.mean(v > .5):.2f}  KS-uniform p {ks:.3f}')
            if kind == 'noise' and g == 'global':
                d = np.array([r['mes'] - r['search_mes'] for r in RR])
                print(f'  global: periodic window MES - search MES: max |d| {np.abs(d).max():.4f}')


if __name__ == '__main__':
    main()
