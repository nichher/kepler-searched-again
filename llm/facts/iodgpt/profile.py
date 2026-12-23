"""profile.json: every setting used for one star, and why. Plain JSON that can be edited by hand.

  {"format": "iodine-c profile", "version": 1, "star": "HD 9407", "base": "v2",
   "settings": {"niter": {"value": 2, "why": "...", "measured": {...}}, ...}, "checksum": "sha256 of base and settings"}

A choice may rest only on the spectrum and on the scatter between pieces of spectrum, never on the scatter of the velocities or on a
published velocity. `choose` returns the version 3 settings, `v2` those of version 2."""
import hashlib, json, os
from . import pipeline

VERSION = 1
WHY = dict(niter='rounds of template improvement: chosen on the tuning nights of version 2 (docs/v2_plan.md)', lsf='11 Gaussians at fixed places; heights free', weights='all pixels count the same (photon weights were not better)',
           chauvenet='pixels that do not fit are rejected by the Chauvenet criterion', osample='model points per pixel', free_tem='depth of the star lines is fitted', free_iod='depth of the iodine lines is fitted')
CHECK = {'niter': (int, 0, 10), 'osample': (int, 2, 16), 'maxiter': (int, 10, 2000), 'ftol': (float, 0, 1e-3), 'weights': ('flat', 'photon')}


def checksum(p): return hashlib.sha256(json.dumps(dict(base=p['base'], settings={k: v['value'] for k, v in p['settings'].items()}), sort_keys=True).encode()).hexdigest()


def v2(star):
    S = {'niter': 2, **{k: v for k, v in pipeline.SETTINGS.items() if not k.startswith('_') and k != 'nthreads'}}
    p = dict(format='iodine-c profile', version=VERSION, star=star, base='v2', settings={k: dict(value=v, why=WHY.get(k, 'version 2 default'), measured={}) for k, v in S.items()}); p['checksum'] = checksum(p); return p


def choose(star, measured=None):
    """The version 3 settings. `measured`: numbers from the star's own spectra (S/N, number of nights, line content, barycentric range).
    On the tuning stars no rule that differs from star to star was better than one setting for all; the only choice left depends on the number of nights."""
    p = v2(star); m = measured or {}; n = m.get('nights', 99); k = 2 if n >= 6 else 1 if n >= 4 else 0; p['base'] = 'v3.0'; p['measured'] = m
    p['settings']['niter'] = dict(value=k, why='rounds of template improvement: two were better than none for every tuning star' if k == 2 else 'few nights, so the template can hardly be improved without the night being measured (a guard, not tested on real data)', measured=dict(nights=n) if m else {}); p['checksum'] = checksum(p); return p


def options(p):
    """(niter, options for iodc.pipeline.Fitter)."""
    o = {k: v['value'] for k, v in p['settings'].items()}; n = o.pop('niter')
    if isinstance(o.get('lsf'), list): o['lsf'] = tuple(o['lsf'])
    return n, o


def validate(p):
    if p.get('format') != 'iodine-c profile': raise ValueError('this is not an iodine-c profile')
    if p.get('version') != VERSION: raise ValueError(f"profile version {p.get('version')} is not supported (this program reads version {VERSION})")
    known = v2('')['settings']
    for k, s in p['settings'].items():
        if k not in known: raise ValueError(f"unknown setting '{k}'. Known: {', '.join(sorted(known))}")
        c, v = CHECK.get(k), s['value']
        if c and isinstance(c[0], str) and v not in c: raise ValueError(f"{k} must be one of {', '.join(c)}")
        if c and not isinstance(c[0], str) and not (isinstance(v, (int, c[0])) and not isinstance(v, bool) and c[1] <= v <= c[2]): raise ValueError(f'{k} must be a number between {c[1]} and {c[2]}')
        if isinstance(known[k]['value'], bool) and not isinstance(v, bool): raise ValueError(f'{k} must be true or false')
    miss = set(known) - set(p['settings'])
    if miss: raise ValueError(f"settings missing from the profile: {', '.join(sorted(miss))}")
    return p


def load(path):
    try: p = json.load(open(path))
    except json.JSONDecodeError as e: raise ValueError(f'{path} is not valid JSON: line {e.lineno}, {e.msg}') from e
    validate(p); c = checksum(p); p['edited_by_hand'] = p.get('checksum') != c; p['checksum'] = c; return p


def save(p, path):
    p = {k: v for k, v in validate(p).items() if k != 'edited_by_hand'}; p['checksum'] = checksum(p); json.dump(p, open(path + '.tmp', 'w'), indent=1); os.replace(path + '.tmp', path)


def edit(p, key, value, why):
    """value: text as typed; JSON values (2, true, "photon") or plain words."""
    try: v = json.loads(value)
    except json.JSONDecodeError: v = value
    if key not in p['settings']: raise ValueError(f"unknown setting '{key}'. Known: {', '.join(sorted(p['settings']))}")
    old = p['settings'][key]['value']; p['settings'][key] = dict(value=v, why=why or f'set by hand (was {json.dumps(old)})', measured={}); validate(p); return p


def show(p):
    out = [f"{p['star']}: profile based on {p['base']}, checksum {p['checksum'][:12]}" + (' (edited by hand since it was written)' if p.get('edited_by_hand') else '')]; base = v2('')['settings']
    for k, s in p['settings'].items():
        v = json.dumps(s['value']); v = v if len(v) < 40 else f"{s['value'][0]}, {len(s['value'][1])} parts" if k == 'lsf' else v[:37] + '...'
        out.append(f"  {'*' if s['value'] != base[k]['value'] else ' '} {k:18s} {v:24s} {s['why']}" + (f"  [measured: {', '.join(f'{a} {b}' for a, b in s['measured'].items())}]" if s.get('measured') else ''))
    return '\n'.join(out + ['  (* = differs from version 2)'])


def compare(a, b):
    D = [(k, a['settings'].get(k, {}).get('value'), b['settings'].get(k, {}).get('value')) for k in sorted(set(a['settings']) | set(b['settings']))]; D = [d for d in D if d[1] != d[2]]
    return '\n'.join([f"{a['star']} ({a['checksum'][:12]})  against  {b['star']} ({b['checksum'][:12]})"] + ([f'  {k:18s} {json.dumps(x)}  ->  {json.dumps(y)}' for k, x, y in D] or ['  same settings']))
