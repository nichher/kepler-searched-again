#!/usr/bin/env python3
"""NST validation driver: one job = dump one star's fold inputs (dump_star.sh), then nst.py run + summary.
Job kinds (validation_jobs.json, public stars only):
  known  {kic, label, P, epoch, dur, masks, rho}         a published planet (Kepler-452b, Kepler-186f)
  flip   {kic, P, epoch, dur, mes, rho}                  a flipped-light-curve detection (pass 1) -> KR_INVERT=1
  inj    {kic, rho, seed}                                random injection, P 5-100 d, target MES 7-10
                                                          (export_tps.py KR_INJECT_RANDOM=1, KR_INJ_MES=7,10)
  noise  {kic, rho, seed}                                flipped star with no selection: (a) NST at a random period
                                                          window (local calibration) and (b) NST at the star's own
                                                          strongest detection of a full search (global calibration)
Usage: run_job.py JOBS.json SHARD NSHARDS OUTDIR [--n N]"""
import json, math, os, re, subprocess, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
sys.path.insert(0, HERE)
import nst  # noqa: E402

COMMON = dict(window=0.01, dur_factor=2.0, chunk=50, n_stars=200038)
STRATA = dict(strata=12, strata_nst=100)        # whole-search estimate (known, noise-global)


def dump(kic, out, env):
    e = dict(os.environ, **env)
    r = subprocess.run([os.path.join(HERE, 'dump_star.sh'), str(kic), out], env=e, capture_output=True, text=True)
    sys.stdout.write(r.stdout); sys.stderr.write(r.stderr[-3000:])
    return r.returncode == 0 and os.path.exists(os.path.join(out, str(kic), 'meta.txt'))


def go(cfg):
    nst.run(cfg); return nst.summary(cfg)


def main():
    jobs = json.load(open(sys.argv[1])); shard, nsh = int(sys.argv[2]), int(sys.argv[3]); outd = sys.argv[4]
    N = int(sys.argv[sys.argv.index('--n') + 1]) if '--n' in sys.argv else 1000
    mine = [j for i, j in enumerate(jobs) if i % nsh == shard]
    dd = os.path.join(os.environ.get('RUNNER_TEMP', '/tmp'), 'nstdumps')
    os.makedirs(outd, exist_ok=True)
    res = []
    for j in mine:
        kind, kic = j['kind'], j['kic']
        tag = f"{kind}_{kic}"
        sd = os.path.join(dd, tag)
        try:
            env = {}
            if kind in ('flip', 'noise'): env['KR_INVERT'] = '1'
            if kind == 'inj':
                env.update(KR_INJECT_RANDOM='1', KR_INJ_PMIN='5', KR_INJ_PMAX='100', KR_INJ_MES='7,10')
            if kind == 'noise': env['NST_FULLFOLD'] = '1'
            if not dump(kic, sd, env):
                res.append(dict(job=tag, error='dump failed')); continue
            d = os.path.join(sd, str(kic))
            base = dict(COMMON, kic=kic, dump=d, rho=j['rho'], n_nst=N, seed=1000 + kic % 100000)
            if kind == 'known':
                cfg = dict(base, strata=12, strata_nst=200, n_nst=max(N, 1000), label=j['label'], P=j['P'], epoch=j['epoch'], dur=j['dur'], masks=j.get('masks', []),
                           out=os.path.join(outd, tag))
                res.append(dict(job=tag, **go(cfg)))
            elif kind == 'flip':
                cfg = dict(base, label='flip', P=j['P'], epoch=j['epoch'], dur=j['dur'], masks=[],
                           out=os.path.join(outd, tag))
                s = go(cfg); s['search_mes'] = j['mes']; res.append(dict(job=tag, **s))
            elif kind == 'inj':
                f = open(os.path.join(d, 'inject.txt')).read().split()
                P, t0, dep, dur, mes_t = (float(x) for x in f[2:7])
                cfg = dict(base, label='inj', P=P, epoch=t0, dur=dur, masks=[], out=os.path.join(outd, tag))
                s = go(cfg); s.update(inj_depth_ppm=dep, inj_target_mes=mes_t); res.append(dict(job=tag, **s))
            elif kind == 'noise':
                r = np.random.default_rng(j['seed'])
                P = float(math.exp(r.uniform(math.log(5), math.log(100))))
                dur = float(r.choice([2.5, 3.0, 3.5, 4.5, 5.0, 6.0, 7.5]))
                # (a) random window: the "detection" is the periodic maximum in the window (found by nst.run)
                cfg = dict(base, label='noise-window', P=P, epoch=0.0, dur=dur, masks=[], out=os.path.join(outd, tag + '_win'),
                           find_epoch=True)
                res.append(dict(job=tag + '_win', **go(cfg)))
                # (b) the star's strongest detection of the full search (kr_search pass 1)
                t = [l.split() for l in open(os.path.join(d, 'kr_status.txt')) if l.startswith('tce ')]
                if t:
                    f = t[0]
                    cfg = dict(base, **STRATA, label='noise-global', P=float(f[5]), epoch=float(f[6]), dur=float(f[3]), masks=[],
                               out=os.path.join(outd, tag + '_glob'))
                    s = go(cfg); s['search_mes'] = float(f[4]); res.append(dict(job=tag + '_glob', **s))
        except Exception as ex:  # keep the shard going
            res.append(dict(job=tag, error=repr(ex)))
        json.dump(res, open(os.path.join(outd, f'results_shard{shard}.json'), 'w'), indent=1)
    print(f'shard {shard}: {len(res)} results')


if __name__ == '__main__':
    main()
