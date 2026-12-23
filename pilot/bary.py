"""Why do some of our velocities follow the motion of the Earth? Three re-analyses of the nights that the second batch left on this machine.
usage: bary.py LIST PILOT_FOLDER CACHE OUT [--gb 4.5] [--jobs 8] [--min-nights 12] [--stars N]

  real1  the star's own template, 0, 1 and 2 rounds of improvement (nothing is fetched)
  made1  the same nights with made-up spectra whose true velocity never changes: truth = the star's own template, start = the same template
  real2  a second template from another night (rules `next`, same slit for the hot star), 0 to 2 rounds; fetches frames until --gb is reached
  made2  made-up spectra with the second template as the truth, measured with the first one
Per-star files hold the velocity of every piece of spectrum: they are private. The screen gets counts only. Give the same command again to go on."""
import argparse, glob, json, os, sys, time, traceback
os.environ.update(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
import numpy as np
from concurrent.futures import ProcessPoolExecutor, as_completed
from iodc import archive, combine, core, inject, jobs, newtemplate, nights, pipeline, profile, rules, stages, template

SN2 = 40      # listed S/N (root sum of squares of up to 5 exposures) that a second template night needs


def rounds(O, tem, atlas, opt, nmax=2):
    """[fits with 0, 1, ... nmax rounds]; every night is measured with a template made without it, step by step as in iodc.fit.chain."""
    dates = [o.date for o in O]; T = tem; loo = [tem.flux.copy() for _ in O]; fit = lambda T, o: pipeline.Fitter(atlas, T, nthreads=1, **opt)(o); R = [fit(T, o) for o in O]; out = [[light(r) for r in R]]
    for k in range(1, nmax + 1):
        S = template.Stack(atlas, T, R, lsf=opt.get('lsf')); full = S.solve(())[0].flux
        for g in sorted(set(dates)):
            i = {j for j, d in enumerate(dates) if d == g}; dT = S.solve(i)[0].flux - T.flux
            for j in i: loo[j] = loo[j] + dT
        T = tem.copy(flux=full); del S, R; out.append([light(fit(tem.copy(flux=loo[i]), o)) for i, o in enumerate(O)])
        if k < nmax: R = [fit(T, o) for o in O]
    return [{a: np.array([x[a] for x in L]) for a in L[0]} for L in out]


def light(r): p = r['p']; return dict(v=np.round(r['vel'] - r['dv'], 1).astype(np.float32), tem=p[:, core.TEM].astype(np.float16), iod=p[:, core.IOD].astype(np.float16), res=(np.sqrt(r['chi2'] / np.maximum(r['nused'], 1)) / r['med']).astype(np.float16))


def made(O, truth, atlas):
    S = inject.stitch(truth); X = []
    for i, o in enumerate(O): x = inject.synthetic(o, truth, atlas, 0.0, truth.bvc - o.bvc, float(np.nanmedian(np.where(o.good, o.flux / o.err, np.nan))), seed=1000 + i, lsf_seed=i, night=1.0, stitched=S); x.night, x.date, x.ids = o.night, o.date, o.ids; X.append(x)
    return X


def store(path, R, O, tem, full=True):
    z = dict(jd=[o.jd for o in O], bvc=[o.bvc for o in O], night=[o.night for o in O], ids=[' '.join(o.ids) for o in O], snr=np.array([np.nanmedian(np.where(o.good, o.flux / o.err, np.nan)) for o in O], np.float32), w0=tem.w0, order=tem.order, pix0=tem.pix0, tbvc=tem.bvc, voff=tem.voff)
    for k, L in enumerate(R):
        for a in (L if full else ('v',)): z[f'{a}{k}'] = L[a]
    np.savez_compressed(path + '.tmp.npz', **z); os.replace(path + '.tmp.npz', path)


def spectra(src):
    os.environ['IODC_SCIENCE'] = 'v3.0'; return [o for x in sorted(glob.glob(os.path.join(src, 'nights', '*_0.npz'))) for o in nights.load(x)]


def work(kind, src, dst, af):
    """One star, one kind. Returns (kind, state, seconds, number of nights)."""
    t = time.time(); f = os.path.join(dst, kind + '.npz')
    if os.path.exists(f): return kind, 'done before', 0, 0
    try:
        z = np.load(af); A = z['wave'], z['flux']; O = spectra(src); T1, m1 = newtemplate.load(os.path.join(src, 'template.npz')); opt = profile.options(profile.load(os.path.join(src, 'profile.json')))[1]; opt.pop('nthreads', None)
        if kind[-1] == '2': T2, _ = newtemplate.load(os.path.join(dst, 't2', 'template.npz'))
        if kind == 'real1': R = rounds(O, T1, A, opt); store(f, R, O, T1); check(src, dst, O, R[2], T1, m1)
        elif kind == 'real2': store(f, rounds(O, T2, A, opt), O, T2)
        elif kind == 'made1': store(f, rounds(made(O, T1, A), T1, A, opt), O, T1, False)
        else: store(f, rounds(made(O, T2, A), T1, A, opt), O, T1, False)
        return kind, 'ok', time.time() - t, len(O)
    except Exception:
        with open(os.path.join(dst, kind + '.error.txt'), 'w') as g: g.write(traceback.format_exc())
        return kind, 'failed', time.time() - t, 0


def check(src, dst, O, L, T, meta):
    """Do 2 rounds give the velocities of the second batch again? rms of the difference, m/s, next to what is known of the star and its template."""
    N = stages.read_csv(os.path.join(src, 'night.csv')); S = json.load(open(os.path.join(src, 'plan.json')))['star']; old = {i: v for i, v in zip(N['frames'], N['rv_ms'])}
    x = combine.chunk_series(L['v'].astype(float), None)[0] + np.array([T.bvc - o.bvc for o in O]); rv = combine.bary([o.jd for o in O], x * (1 + 1.1e-5), T.voff, dict(star_ra=S['ra'], star_dec=S['dec'], star_pmra=S['pmra'], star_pmdec=S['pmdec'], star_rv0=S['rv0'], parallax=S['parallax']))[0]
    d = np.array([v - old.get(' '.join(o.ids), np.nan) for v, o in zip(rv, O)]); d = d - np.nanmedian(d); json.dump(dict(star=S, template=meta, nights=len(O), again_ms=float(np.sqrt(np.nanmean(d ** 2)))), open(os.path.join(dst, 'check.json'), 'w'), indent=1)


class Bytes:
    """Counts what is fetched, over all runs into this folder."""
    def __init__(self, path):
        self.n = int(open(path).read() or 0) if os.path.exists(path) else 0; get = archive._fetch
        def f(*a, **k):
            b = get(*a, **k); self.n += len(b)
            with open(path, 'w') as g: g.write(str(self.n))
            return b
        archive._fetch = f


def second(star, src, dst, cache, count, limit):
    """Second template night: the one with most light except the night of the first template. Returns 'ok', 'none', 'no hot star...' or 'limit'."""
    d = os.path.join(dst, 't2'); done = os.path.join(d, 'state.json')
    if os.path.exists(done): return json.load(open(done))['state']
    rules.use('next'); P = json.load(open(os.path.join(src, 'plan.json'))); T = P['template_nights']; first = newtemplate.load(os.path.join(src, 'template.npz'))[1].get('night'); light = lambda k: sum(archive.num(r['sig2nois'], 0) ** 2 for r in T[k][:5]) ** .5
    C = sorted((k for k in T if k != first and light(k) >= SN2), key=lambda k: -light(k)); why = {}; state = 'none'; os.makedirs(d, exist_ok=True)
    S = stages.Star(star, out=d, cache=cache, star_file=os.path.join(src, 'star.json'), quiet=True); S.dir = d
    for k in C[:3]:
        if count.n > limit: return 'limit'
        try: stages.make_template(S, P, k); state = 'ok'; break
        except stages.Unusable as e: why[k] = str(e); state = 'not possible'
    [os.remove(f) for f in glob.glob(os.path.join(d, 'template_spectra*.npz'))]; json.dump(dict(state=state, why=why, candidates=C), open(done, 'w'), indent=1); return state


def main():
    p = argparse.ArgumentParser(); [p.add_argument(x) for x in ('list', 'pilot', 'cache', 'out')]; p.add_argument('--gb', type=float, default=4.5); p.add_argument('--jobs', type=int, default=8); p.add_argument('--min-nights', type=int, default=12); p.add_argument('--stars', type=int, default=0); a = p.parse_args(); os.umask(0o077); os.makedirs(a.out, exist_ok=True)
    say = lambda *x: print(time.strftime('%H:%M'), *x, flush=True); X = []
    for l in open(a.list):
        k = archive.key(l.split('#')[0].split(',')[0]); s = os.path.join(a.pilot, k)
        if k and all(os.path.exists(os.path.join(s, f)) for f in ('night.csv', 'template.npz', 'profile.json', 'plan.json', 'star.json')):
            n = len(glob.glob(os.path.join(s, 'nights', '*_0.npz')))
            if n >= a.min_nights: X.append((n, k, s, os.path.join(a.out, k)))
    X.sort(key=lambda x: (-x[0], x[1])); X = X[:a.stars or None]; af = stages.atlas_file(a.cache); stages.atlas(a.cache)
    if not X: sys.exit('no star with stored nights was found: is the folder of the second batch still there?')
    [os.makedirs(x[3], exist_ok=True) for x in X]; say(f'{len(X)} stars, {sum(x[0] for x in X)} nights'); bad = 0
    def run(tasks, name):
        nonlocal bad
        t = time.time(); ok = n = 0; s = 0.0
        with ProcessPoolExecutor(a.jobs, initializer=jobs._start) as E:
            for f in as_completed([E.submit(work, *q, af) for q in tasks]): k, state, sec, m = f.result(); ok += state != 'failed'; n += m; s += sec
        bad += len(tasks) - ok; say(f'{name}: {ok} of {len(tasks)} stars, {n} new nights, {(time.time() - t) / 60:.0f} min ({s / 60:.0f} min of one core)')
    run([('real1', x[2], x[3]) for x in X], 'real spectra, first template')
    C = [json.load(open(os.path.join(x[3], 'check.json')))['again_ms'] for x in X if os.path.exists(os.path.join(x[3], 'check.json'))]
    if C: say(f'same velocities as the second batch within 0.5 m/s: {sum(c < 0.5 for c in C)} of {len(C)} stars')
    run([('made1', x[2], x[3]) for x in X], 'made-up spectra, first template')
    count = Bytes(os.path.join(a.out, 'bytes.txt')); states = {}; t = time.time(); fails = 0
    for n, k, s, d in X:
        try: q = second(k, s, d, a.cache, count, a.gb * 1e9)
        except Exception: q = 'failed'; bad += 1; fails += 1; open(os.path.join(d, 't2.error.txt'), 'w').write(traceback.format_exc())
        states[q] = states.get(q, 0) + 1
        if fails >= 5: say('five failures: no more second templates in this run'); break
    say(f'second templates: {states}; {count.n / 1e9:.2f} GB fetched in all, {(time.time() - t) / 60:.0f} min now'); Y = [x for x in X if os.path.exists(os.path.join(x[3], 't2', 'template.npz'))]
    run([('real2', x[2], x[3]) for x in Y], 'real spectra, second template'); run([('made2', x[2], x[3]) for x in Y], 'made-up spectra, second template as the truth'); say('finished' if not bad else f'finished, {bad} pieces of work failed: give the command again'); return bool(bad)


if __name__ == '__main__': sys.exit(main())
