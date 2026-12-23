"""One star-night from the archive to spectra on disk. Raw frames are deleted as soon as their night is stored.

Output per group of exposures (exposures more than 30 minutes apart are kept apart): nights/<UT date>_<n>.npz with
  flux, err [exposure, 16, 4076] (e-) of the exposures that are used, coef [exposure, 5] (their wavelength scale: hires.dispersion),
  ids, frames (JSON: times, quality numbers and flags of every exposure, used or not),
  act_flux, act_err, act_wave [exposure, 4, ...] (H-alpha and Ca II orders), act_order, act_jd, act_bvc, act_saturated.
load() adds the exposures up, or returns them one by one."""
import hashlib, io, json, os
import numpy as np
from . import archive, flags, hires, rules

GAP_DAYS = 30 / 1440.0
FLAT_DAYS = 120      # frozen rules: a stored pixel flat may be used for nights up to this far away. Default: the nearest nights are searched up to here, then up to two years
RULES = 1      # goes up when the default rules change: nights extracted by an earlier build are then not mixed with new ones


def revision(): return RULES if rules.frozen() else [RULES, rules.REVISION]


def _day(d):
    import datetime
    return datetime.date(int(d[:4]), int(d[4:6]), int(d[6:8])).toordinal()


def discard(raw, rows):
    """Delete the raw frames of these exposures, and nothing else in the folder."""
    for r in rows:
        try: os.remove(os.path.join(raw, r['koaid'] + '.fits'))
        except FileNotFoundError: pass


def flat_file(work, name):
    """name: a date (frozen rules), or date_second of the first quartz frame (default)."""
    return os.path.join(work, 'flats' if len(name) == 8 else 'flats_own', f'flat_{name}.npy')


GREEN = 2      # extension number of the green CCD. The iodine lines lie on it alone, so a frame of which only the velocity part is used is not needed further


def _use_frame(row, raw, last, use):
    """use(opened file, its bytes, partial or not) for a raw frame (archive.frame). A damaged file that was already in the folder is fetched once more."""
    from astropy.io import fits
    there = os.path.exists(os.path.join(raw, row['koaid'] + '.fits'))
    def go():
        b, part = archive.frame(row, raw, last)      # the file is read once
        with fits.open(io.BytesIO(b)) as g: return use(g, b, part)
    try: return go()
    except (hires.CutError, OSError, TypeError, ValueError) as e:
        if not there or getattr(e, 'errno', None): raise
    discard(raw, [row]); return go()


def _make_flat(rows, name, work, raw, keep_raw, log=None):
    from hires2 import extract2 as E
    from . import fast
    raw = raw or os.path.join(work, 'raw'); imgs = 0; f = flat_file(work, name)
    part = []
    for r in rows:
        imgs, p, n = _use_frame(r, raw, None if keep_raw else GREEN, lambda g, b, p: (hires.electrons(g, add=imgs)[0], p, len(b))); part += [n] * p
        if not keep_raw: discard(raw, [r])
    pf = fast.pixel_flat(imgs) if fast.on() else E.pixel_flat([imgs])[0]; t = os.path.join(os.path.dirname(f), 'tmp.npy'); np.save(t, pf.astype(np.float32)); os.replace(t, f)
    if part and log: log(f'flat {name}: {len(part)} of {len(rows)} quartz frames fetched as partial files, up to the end of the green CCD ({sum(part) / 1e6:.0f} MB)')
    return pf


def choose_flat(date, frame, cache, n=10):
    """Quartz frames for a night by a fixed rule that does not look at what is stored: the night's own, else those of the nearest night that has at
    least 3 frames with the same grating angles (the earlier one of two equally near), within two years."""
    rows = archive.flats(archive.night(date, cache), frame, n)
    if len(rows) >= 3: return rows
    for days in (FLAT_DAYS, 730):
        N = archive.flat_nights(date, days, cache)
        for d in sorted(N, key=lambda d: (abs(_day(d) - _day(date)), d)):
            rows = archive.flats(N[d], frame, n)
            if len(rows) >= 3: return rows
    raise hires.FrameError('no matching flat frames this night or within two years')


def pixel_flat(date, frame, work, cache, log, max_days=FLAT_DAYS, n=10, raw=None, keep_raw=False):
    """Name of the stored pixel-to-pixel response to use for a night (see flat_file), made if it is not there yet."""
    if not rules.safe(): return _frozen_flat(date, frame, work, cache, log, max_days, n, raw, keep_raw)
    import fcntl
    rows = choose_flat(date, frame, cache, n); k = rows[0]['koaid']; name = k[3:11] + '_' + k[12:]; f = flat_file(work, name); os.makedirs(os.path.dirname(f), exist_ok=True)
    with open(os.path.join(os.path.dirname(f), '.lock'), 'w') as lock:      # two programs must not make the same flat
        fcntl.flock(lock, fcntl.LOCK_EX)
        if not os.path.exists(f): pf = _make_flat(rows, name, work, raw, keep_raw, log); log(f'{k[3:11]}: pixel flat from {len(rows)} quartz frames, pixel scatter {np.std(pf[pf != 1]):.4f}')
    if k[3:11] != date: log(f'{date}: no matching flats this night; using those of {k[3:11]}')
    return name


def _frozen_flat(date, frame, work, cache, log, max_days, n, raw, keep_raw):
    """Date of the stored pixel-to-pixel response to use for a night: one close in time, else made from up to n quartz frames of the night."""
    import fcntl
    d = os.path.join(work, 'flats'); os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, '.lock'), 'w') as lock:      # two programs must not make the same flat
        fcntl.flock(lock, fcntl.LOCK_EX); have = sorted((abs(_day(f[5:13]) - _day(date)), f[5:13]) for f in os.listdir(d) if f.startswith('flat_') and f.endswith('.npy'))
        if have and have[0][0] <= max_days: return have[0][1]
        rows = archive.flats(archive.night(date, cache), frame, n)
        if len(rows) < 3:
            if have and have[0][0] <= 2 * 365: log(f'{date}: no matching flats; using the flat of {have[0][1]}'); return have[0][1]
            raise hires.FrameError(f'only {len(rows)} matching flat frames this night and no other flat within two years')
        pf = _make_flat(rows, date, work, raw, keep_raw, log)
        log(f'{date}: pixel flat from {len(rows)} quartz frames, pixel scatter {np.std(pf[pf != 1]):.4f}'); return date


def _frame(row, pf, raw, star, atlas, like, activity, whole=True):
    """whole=False: without the activity orders (blue and red CCD) only the first part of the file is fetched, up to the end of the green CCD."""
    def use(g, b, part): h = g[0].header; hires.check(h); jd, bvc, _ = hires.times(h, star, False, row['koaid']); jdf, _, how = hires.times(h, star, True); return h, jd, bvc, jdf, how, hires.extract(g, pf, atlas, like, activity), hashlib.sha256(b).hexdigest() + (f' (first {len(b)} bytes)' if part else ''), len(b) if part else 0
    h, jd, bvc, jdf, how, x, sha, part = _use_frame(row, raw, None if whole or activity else GREEN, use)
    x.update(koaid=row['koaid'], sep=row.get('sep'), jd=jd, jd_flux=jdf, midpoint=how, bvc=bvc, light=float(np.nanmedian(x['flux'])), target=str(h.get('TARGNAME', '')), exptime=hires.length(h), by_position=bool(row.get('by_position')), time_doubt=hires.time_doubt(h), exm=archive.num(h.get('EXM0FWMP')) if archive.num(h.get('EXM0SSUM'), 0) > 0 else None, airmass=archive.num(h.get('AIRMASS')), deck=str(h.get('DECKNAME', '')),
             progid=row.get('progid', ''), pi=row.get('progpi', ''), sha256=sha, partial_bytes=part, **hires.sky(jd, star)); return x


def attempt(*a):
    """_frame, with the reason instead of the result for a frame that cannot be used."""
    try: return _frame(*a)
    except hires.FrameError as e: return str(e)[:200]
    except OSError as e:
        if e.errno: raise      # the computer's fault (full disk, no rights), not the frame's: stop, and try this frame again next time
        return str(e)[:200]


QUALITY = ('koaid', 'by_position', 'jd', 'jd_flux', 'midpoint', 'light', 'bvc', 'exptime', 'exm', 'time_doubt', 'n_segments', 'sep', 'airmass', 'deck', 'target', 'progid', 'pi', 'sha256', 'snr', 'corr', 'shift_px', 'shift_scatter_px', 'saturated', 'repaired', 'background', 'spatial_shift', 'lost_orders', 'sun_alt', 'moon_alt', 'moon_dist', 'moon_lit', 'flags')


def _json(x): return {k: (round(v, 6) if isinstance(v, float) and not k.startswith('jd') else v) for k, v in x.items()}


def write(path, G, star, flat_date):
    """Store the exposures G (list of frame dicts) that carry no fatal flag."""
    use = [g for g in G if not flags.fatal(g['flags'])]
    if not use: return None
    act = [g['activity'] for g in use if g.get('activity')]
    z = dict(flux=np.array([g['flux'] for g in use], np.float32), err=np.array([g['err'] for g in use], np.float32), coef=np.array([g['coef'] for g in use]), ids=np.array([g['koaid'] for g in use]), frames=json.dumps([_json({k: g[k] for k in QUALITY}) for g in G]), star=star['name'], flat=flat_date)
    if act: z.update(act_flux=np.array([a['flux'] for a in act]), act_err=np.array([a['err'] for a in act]), act_wave=np.array([a['wave'] for a in act], np.float64)[:, :, ::16], act_order=act[0]['order'],
                     act_saturated=np.array([a['saturated'] for a in act]), act_jd=np.array([g['jd'] for g in use if g.get('activity')]), act_bvc=np.array([g['bvc'] for g in use if g.get('activity')]))
    np.savez_compressed(path + '.tmp.npz', **z); os.replace(path + '.tmp.npz', path); return path


def is_done(out, date, rows=None, drop=True):
    """With rows: also False, and with drop=True the old files are removed, if the night was made from other exposures."""
    f = os.path.join(out, f'{date}.done')
    if not os.path.exists(f): return False
    with open(f) as g: q = json.load(g); s = q.get('science', 'an earlier version')
    if s != rules.name(): raise RuntimeError(f'{date} was extracted with other rules ({s}, now {rules.name()}): use another --out folder, or --fresh to start again')
    if q.get('rules', 0) != revision(): raise RuntimeError(f'{date} was extracted by another version of the program: use another --out folder, or --fresh to start again')
    if rows is not None and sorted(q['frames']) != sorted(r['koaid'] for r in rows): [os.remove(p) for p in [f] + [os.path.join(out, x) for x in q['files']] if drop and os.path.exists(p)]; return False
    return True


def give_up(out, date, rows, why):
    """Record a night that cannot be used at all."""
    os.makedirs(out, exist_ok=True); json.dump(dict(files=[], failed={'night': why}, science=rules.name(), rules=revision(), frames=[r['koaid'] for r in rows]), open(os.path.join(out, f'{date}.done'), 'w'))


def finish(star, date, rows, X, out, fd, log=print):
    """Flags, groups and stores the frames X of one night (results of attempt(), in the order of rows). Exposures that fail are recorded,
    never silently dropped. The night counts as done only when its files are complete."""
    os.makedirs(out, exist_ok=True); done = os.path.join(out, f'{date}.done'); F = []; failed = {}
    for r, x in zip(rows, X):
        if isinstance(x, str): failed[r['koaid']] = x; log(f"{r['koaid']}: left out: {x}"); continue
        x['flags'] = flags.frame(x, star); F.append(x)
        if flags.fatal(x['flags']): failed[r['koaid']] = flags.explain(flags.fatal(x['flags'])); log(f"{r['koaid']}: left out: {failed[r['koaid']]}")
    groups = []
    for x in sorted(F, key=lambda x: x['jd']):
        if groups and x['jd'] - groups[-1][-1]['jd'] < GAP_DAYS: groups[-1].append(x)
        else: groups.append([x])
    files = [f for f in (write(os.path.join(out, f'{date}_{i}.npz'), g, star, fd) for i, g in enumerate(groups)) if f]
    json.dump(dict(files=[os.path.basename(f) for f in files], failed=failed, flat=fd, science=rules.name(), rules=revision(), frames=[r['koaid'] for r in rows]), open(done + '.tmp', 'w'), indent=1); os.replace(done + '.tmp', done)
    log(f"{date}: {len(rows) - len(failed)} of {len(rows)} exposures, {len(files)} group(s), S/N per pixel " + ', '.join(f"{np.sqrt(sum(x['snr'] ** 2 for x in g if not flags.fatal(x['flags']))):.0f}" for g in groups)); return files


def load(path, per_exposure=False, midpoint='flux'):
    """The spectra of one file as a list of iodc.data.Obs: one co-add, or with per_exposure=True one per exposure.
    midpoint: 'flux' uses the exposure meter where the header has it, 'geometric' never. .midpoint says what was used."""
    from . import data
    z = np.load(path); Q = {q['koaid']: q for q in json.loads(str(z['frames']))}; ids = [str(k) for k in z['ids']]; name = os.path.basename(path)[:-4]
    def obs(flux, err, wave, k, tag):
        q = [Q[ids[i]] for i in k]; w = np.array([a.get('light', 1.0) for a in q]); jd = [a['jd_flux'] if midpoint == 'flux' and 'jd_flux' in a else a['jd'] for a in q]
        t = float(w @ jd / w.sum()) if 'jd' not in z.files else float(z['jd']); b = float(w @ [a['bvc'] for a in q] / w.sum()) if 'bvc' not in z.files else float(z['bvc']); o = data.Obs.from_arrays(flux, err, wave, t, b); how = {a.get('midpoint', 'geometric') if midpoint == 'flux' and 'jd' not in z.files else 'geometric' for a in q}
        o.path, o.night, o.date, o.ids, o.index, o.frames, o.meta, o.midpoint = path, name + tag, name.split('_')[0], [ids[i] for i in k], list(k), list(Q.values()), z, how.pop() if len(how) == 1 else 'mixed'; return o
    if z['flux'].ndim == 2:      # files that hold only the sum
        if per_exposure: raise ValueError(f'{path} holds only the sum of its exposures: extract the night again for one velocity per exposure')
        return [obs(z['flux'].astype(float), z['err'].astype(float), z['wave'].copy(), range(len(ids)), '')]
    F, S = z['flux'].astype(float), z['err'].astype(float); W = [hires.dispersion(c, F.shape[2]) for c in z['coef']]
    if per_exposure: return [obs(F[i], S[i], W[i], [i], f'_{i}') for i in range(len(F))]
    return [obs(F.sum(0), np.sqrt((S ** 2).sum(0)), np.average(W, axis=0, weights=[Q[k]['light'] for k in ids]), range(len(F)), '')]
