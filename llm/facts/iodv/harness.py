"""Run a named variant on the tuning stars and score it. Results are appended to out/variants.jsonl."""
import glob, json, os, time, pickle
import numpy as np
from . import data, pipeline, combine, evaluate
HP = os.environ.get('IODC_DATA', os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'data'))      # see README: layout of the data directory
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
HIRESRV = os.path.join(ROOT, 'extraction')      # the v1 extraction package (archive access, calibration choice)
TUNE = ('75732', '185144', '10700', '9407')
_cache = {}


def atlas(k='003'):
    return data.load_atlas(f'{HP}/atlas/keck_i2_nso1993_{k}.h5')


NEW = HP + '/coadd_extra'


def observations(star, root=HP + '/coadd', extra=False):
    """extra=True: the enlarged set (original co-adds plus work/coadd), in date order."""
    if (star, extra) not in _cache:
        files = glob.glob(f'{root}/{star}/*.fits') + (glob.glob(f'{NEW}/{star}/*.fits') if extra else [])
        O = [data.Obs(f) for f in sorted(files, key=lambda f: os.path.basename(f).split('_')[1])]
        for o in O:
            o.ids = [str(o.header[k]).split('/')[-1].replace('.fits', '') for k in o.header if k.startswith('COADD')]
            o.truth, o.ntruth = evaluate.night_truth(star, o.ids)
        for f, o in zip(sorted(files, key=lambda f: os.path.basename(f).split('_')[1]), O): o.night = os.path.basename(f).split('_')[1]
        _cache[(star, extra)] = O
    return _cache[(star, extra)]


def template(star):
    return data.Template(f'{HP}/templates/{star}_template.h5')


def run_star(star, tem=None, obs=None, comb=None, keep=False, refine=0, **opt):
    """refine: number of joint-template iterations; every iteration is scored in s['history'] (diff_rms, slope)."""
    from . import template as tmod
    tem = tem or template(star); obs = obs or observations(star); hist = []
    def fit(T):
        F = pipeline.Fitter(atlas(), T, **opt); return [F(o) for o in obs]
    R = fit(tem)
    for _ in range(refine):
        a = finish(star, tem, obs, R, **(comb or {})); hist.append((round(a['diff_rms'], 2), round(a['slope'], 3)))
        tem = tem.copy(flux=tem.flux + tmod.correction(atlas(), tem, R, lsf=opt.get('lsf'))[0]); R = fit(tem)
    s = finish(star, tem, obs, R, **(comb or {})); s['history'] = hist; s['tem'] = tem
    return (s, R) if keep else s


def finish(star, tem, obs, R, orders=None, **comb):
    if orders is not None: comb['good'] = (tem.order >= orders[0]) & (tem.order <= orders[1])
    V = np.array([r['vel'] - r['dv'] for r in R]); E = np.array([r['verr'] for r in R]); dv = np.array([r['dv'] for r in R])
    rv, err, off, sig, W = combine.chunk_series(V, E, **comb)
    jd = np.array([o.jd for o in obs]); bc, bjd = combine.bary(jd, rv + dv, tem.voff, combine.load_stars()[star])
    tr = np.array([o.truth for o in obs]); s = evaluate.score(bc, tr)
    s.update(rv=bc, err=err, bjd=bjd, truth=tr, V=V, off=off, sig=sig, bvc=np.array([o.bvc for o in obs]), W=W,
             med_err=float(np.median(err)), c2c=float(np.nanmedian(combine.robust_sd(V - off, 1))), sigchunk=float(np.nanmedian(sig)))
    return s


def variant(name, stars=TUNE, comb=None, note='', tems=None, log=True, **opt):
    if log and os.path.exists(ROOT + '/out/variants.jsonl') and any(json.loads(l)['name'] == name for l in open(ROOT + '/out/variants.jsonl')):
        print(name, 'already done'); return None     # resumable after a restart
    t = time.time(); out = {}
    for st in stars:
        out[st] = run_star(st, tem=(tems or {}).get(st), comb=comb, **opt)
    line = ' | '.join(f"{st}: rms {o['rms']:.1f} d {o['diff_rms']:.1f} sl {o['slope']:.2f}±{o['slope_err']:.2f} e {o['med_err']:.1f}" if st == '75732'
                      else f"{st}: rms {o['rms']:.1f} d {o['diff_rms']:.1f} e {o['med_err']:.1f}" for st, o in out.items())
    print(f'{name:34s} {line}  [{time.time() - t:.0f}s]', flush=True)
    if log:
        keys = ('n', 'rms', 'truth_rms', 'diff_rms', 'diff_mad', 'slope', 'slope_err', 'med_err', 'c2c', 'sigchunk')
        with open(ROOT + '/out/variants.jsonl', 'a') as f:
            f.write(json.dumps(dict(name=name, note=note, t=time.strftime('%FT%TZ', time.gmtime()), res={st: {**{k: o[k] for k in keys}, 'history': o['history']} for st, o in out.items()})) + '\n')
    return out
