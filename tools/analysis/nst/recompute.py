#!/usr/bin/env python3
"""Recompute every validation summary from the downloaded artifacts with the current nst.py (tail models,
trial counts), then print the validation tables for each tail model.
Usage: recompute.py JOBS.json ARTDIR [ARTDIR ...]"""
import glob, json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import nst  # noqa: E402
from scipy.stats import kstest  # noqa: E402

jobs = {f"{j['kind']}_{j['kic']}": j for j in json.load(open(sys.argv[1]))}
res = {}
for d in sys.argv[2:]:
    for f in glob.glob(os.path.join(d, 'results_shard*.json')):
        for r in json.load(open(f)): res[r['job']] = r
rows = []
for d in sys.argv[2:]:
    for jd in sorted(glob.glob(os.path.join(d, '*', 'periodic.json'))):
        jd = os.path.dirname(jd); tag = os.path.basename(jd)
        if not glob.glob(os.path.join(jd, 'chunk_*.npz')): continue
        per = json.load(open(os.path.join(jd, 'periodic.json')))
        base = tag.replace('_win', '').replace('_glob', '')
        j = jobs.get(base, {})
        P, dur = (j['P'], j['dur']) if j.get('kind') in ('flip', 'known') else (per['best']['P'], per['best']['dur'])
        cfg = dict(out=jd, P=P, dur=dur, n_stars=200038, window=per.get('window', 0.01), n_boot=0,
                   find_epoch=tag.endswith('_win'), dump='')
        try:
            o = nst.summary(cfg, quiet=True)
        except Exception as ex:
            print('skip', tag, repr(ex)[:100]); continue
        o['job'] = tag; o['kind'] = j.get('kind'); o['search_mes'] = j.get('mes')
        o['inj_target_mes'] = res.get(tag, {}).get('inj_target_mes')
        rows.append(o)
json.dump(rows, open('recomputed.json', 'w'), indent=1)


def ks(v):
    v = np.asarray([x for x in v if x is not None and np.isfinite(x)], float)
    return kstest(v, 'uniform').pvalue if len(v) > 2 else float('nan'), len(v)


def line(name, v):
    v = np.asarray([x for x in v if x is not None and np.isfinite(x)], float)
    if not len(v): return
    p, n = ks(v)
    print(f'  {name:34s} n {n:3d} median {np.median(v):9.3g}  <1% {np.mean(v < .01):.2f}  <5% {np.mean(v < .05):.2f}  >50% {np.mean(v > .5):.2f}  KS-U p {p:.3f}')


for kind in ('known', 'noise', 'flip', 'inj'):
    R = [r for r in rows if r['kind'] == kind]
    if not R: continue
    print(f'\n== {kind}: {len(R)}')
    if kind == 'known':
        for r in R:
            print(json.dumps({k: r.get(k) for k in ('job', 'mes', 'R', 'fap_local', 'fap_local_gumbel', 'fap_star', 'fap_star_gumbel',
                                                     'fap_star_strata', 'fap_star_strata_gumbel', 'fap_survey_paper',
                                                     'fap_survey_paper_gumbel', 'fap_survey_paper_strata', 'fap_survey_paper_strata_gumbel')}))
        continue
    if kind == 'inj':
        d = [r['mes'] - r['inj_target_mes'] for r in R if r['inj_target_mes']]
        print(f'  measured - target MES median {np.median(d):+.2f}; measured MES >= 7.1: {sum(r["mes"] >= 7.1 for r in R)}/{len(R)}')
    if kind == 'flip':
        d = np.array([r['mes'] - r['search_mes'] for r in R])
        print(f'  window MES - search MES: |d| < 0.01 for {(np.abs(d) < 0.01).sum()}/{len(d)}, max |d| {np.abs(d).max():.3f}')
    for key in ('fap_local', 'fap_local_gumbel', 'fap_star', 'fap_star_gumbel', 'fap_star_strata', 'fap_star_strata_gumbel',
                'fap_survey_paper', 'fap_survey_paper_gumbel', 'fap_survey_paper_strata', 'fap_survey_paper_strata_gumbel'):
        line(key, [r.get(key) for r in R])
    if kind == 'flip':
        for key, k71 in (('fap_star', 'S_R_7p1'), ('fap_star_gumbel', 'S_R_7p1_gumbel'), ('fap_star_strata', 'S_strata_7p1'),
                         ('fap_star_strata_gumbel', 'S_strata_7p1_gumbel')):
            u = [min(1.0, r[key] / r[k71]) for r in R if r.get(k71) and r.get(key) is not None]
            line(f'cond {key}/S(7.1)', u)
            print(f'      median S(7.1) {np.median([r[k71] for r in R if r.get(k71)]):.3f}')
