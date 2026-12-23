"""The steps of `iodine-c run`, one function per step, each restartable. Everything of one star lives in one folder:

  plan.json        the star, the nights chosen, and what was left out and why
  template.npz     the star's own spectrum;  profile.json  the settings used and why
  nights/          extracted spectra and per-exposure quality (one file per group of exposures)
  fits/            results of every fitting pass
  night.csv, activity.csv, chunks.npz, report.html     the results (format: docs/schema.md)"""
import csv, glob, hashlib, json, os, shutil, time
import numpy as np
from . import archive, data, hires, jobs, nights, newtemplate, rules

SCHEMA = '3.0'
NEAR = 60      # arcsec: 55 Cnc's companion star, 85 arcsec away, was observed too and must not be mixed in
FRAME_MB, GREEN_MB, FLAT_FRAMES, SEC_FRAME, SEC_FIT = 17.7, 11.8, 10, 0.5, 2.3      # raw file size, and up to the end of the green CCD; seconds per exposure besides download; CPU seconds per night and fitting pass


class Unusable(RuntimeError):
    """The archive does not hold what this method needs for this star. Not a fault, and trying again does not help."""


class Star:
    """Paths of one star's folder, the shared cache, and a log that goes to the screen and to log.txt."""

    def __init__(self, name, out='.', cache=None, star_file=None, quiet=False, raw=None):
        self.cache = cache or os.path.join(os.environ.get('IODC_CACHE', os.path.join(os.path.expanduser('~'), '.cache', 'iodine-c'))); os.makedirs(self.cache, exist_ok=True); self.quiet = quiet
        self.info = json.load(open(star_file)) if star_file else archive.resolve(name, self.cache); self.info.setdefault('name', name); self.info.setdefault('aliases', [name])
        miss = [k for k in ('ra', 'dec', 'pmra', 'pmdec', 'parallax', 'rv0') if k not in self.info]
        if miss: raise ValueError(f'the star file lacks {", ".join(miss)}')
        self.dir = os.path.join(out, archive.key(self.info['name'])); self.raw = os.path.expanduser(raw) if raw else os.path.join(self.cache, 'work', 'raw', archive.key(self.info['name'])); os.makedirs(self.dir, exist_ok=True)

    def path(self, *a): return os.path.join(self.dir, *a)

    def log(self, m):
        if not self.quiet: print(m, flush=True)
        with open(self.path('log.txt'), 'a') as f: f.write(time.strftime('%FT%TZ ', time.gmtime()) + m + '\n')


def atlas_file(cache): return os.path.join(cache, 'keck_i2_930317R0.003.npz')


def atlas(cache):
    """The iodine reference spectrum of the Keck cell; fetched once from the NSO archive and converted."""
    f = atlas_file(cache)
    if not os.path.exists(f):
        from . import atlas as A
        A.fetch(f, archive)
    z = np.load(f); return z['wave'], z['flux']


# ---------------------------------------------------------------- find
def find(S, max_nights=None, start=None, end=None, dates=None, within=None, also=()):
    if also: S.info['aliases'] = [*S.info['aliases'], *also]
    L = archive.find(S.info, S.cache, within=within or (NEAR if rules.safe() else None), names=rules.safe()); N = sorted(L['iodine'])
    if dates: miss = [d for d in dates if d not in L['iodine']]; N = [d for d in N if d in dates]; [S.log(f'{d}: no supported public iodine exposure of this star') for d in miss]
    if start: N = [d for d in N if d >= start]
    if end: N = [d for d in N if d <= end]
    if max_nights and len(N) > max_nights: N = [N[i] for i in sorted({int(round(k)) for k in np.linspace(0, len(N) - 1, max_nights)})]      # spread evenly over the time span
    names = sorted({r['targname'] for d in N for r in L['iodine'][d]})
    if len(names) > 1 and not rules.safe(): S.log(f"these exposures carry several target names: {', '.join(names)}. If one of them is another star, choose the nights with --nights")
    if rules.safe():
        if L['adopted']: S.log(f"no exposure carries the name {S.info['name']}; the name used there is taken to be {L['adopted']}")
        for k, j in sorted(L['names'].items(), key=lambda x: -x[1]['n']):
            if j['verdict'] != 'same' and k != L['adopted']: S.log(f"target name {k or '(empty)'}: {j['n']} exposures, median {j['median_arcsec']:.0f} arcsec from the star: " + {'other': f'another star, left out (if it is this star: --also "{k}")', 'elsewhere': f'not a known name and not at the position of the star, left out (if it is this star: --also "{k}")', 'position': 'not a known name, but at the position of the star: used, with the flag check_name'}[j['verdict']])
    P = dict(star=S.info, science=rules.name(), target_names=names, names_judged=L['names'], nights={d: L['iodine'][d] for d in N}, nights_public=len(L['iodine']), template_nights=L['template'], rejected=L['rejected'], made=time.strftime('%FT%TZ', time.gmtime()))
    json.dump(P, open(S.path('plan.json'), 'w'), indent=1); return P


def plan(S):
    f = S.path('plan.json')
    if not os.path.exists(f): raise FileNotFoundError(f'{f} is missing: run `iodine-c find` first')
    return json.load(open(f))


def estimate(S, P, cores=1, mbps=2.5, niter=2, njobs=1, keep_raw=False):
    """Rough time and disk for what is still to do."""
    todo = [d for d in P['nights'] if not nights.is_done(S.path('nights'), d, P['nights'][d], False)]; n = sum(len(P['nights'][d]) for d in todo); fl = 0; last = -10 ** 9
    for d in sorted(todo):
        if rules.safe() or nights._day(d) - last > nights.FLAT_DAYS: fl += FLAT_FRAMES; last = nights._day(d)
    t = 0 if os.path.exists(S.path('template.npz')) else 15; mb = FRAME_MB * n + (FRAME_MB if keep_raw else GREEN_MB) * (fl + t); dl = mb / mbps; ex = (n + t) * SEC_FRAME; fit = len(P['nights']) * SEC_FIT * (niter + 1) / max(cores, 1)
    return dict(nights=len(P['nights']), nights_to_fetch=len(todo), frames=n + fl + t, download_mb=mb, jobs=njobs, disk_mb=60 + (11.2 * fl / FLAT_FRAMES if rules.safe() else 0) + 2.0 * len(P['nights']) + 1.3 * len(P['nights']) * niter + 40, seconds=(dl + ex if njobs == 1 else max(dl, (dl + ex) / njobs)) + fit, download_s=dl, extract_s=ex, fit_s=fit)


# ---------------------------------------------------------------- extract
def extract(S, P, keep_raw=False, min_free_gb=1.0, activity=True, njobs=1, max_raw_gb=None):
    """All nights of the plan that are not done yet. The flats come first, in the order of the dates, so the choice of the flat (and with it every
    number) does not depend on the number of jobs. Raw frames, also those that were in the raw folder
    before, are deleted when their night is stored. max_raw_gb: about how much of them may wait on the disk at one time."""
    atlas(S.cache); work = os.path.join(S.cache, 'work'); out = S.path('nights'); flat = {}
    todo = [(d, sorted(rows, key=lambda r: r['koaid'])) for d, rows in sorted(P['nights'].items()) if not nights.is_done(out, d, rows)]
    def room(d):
        if shutil.disk_usage(S.dir).free < min_free_gb * 1e9: raise RuntimeError(f'less than {min_free_gb} GB free on the disk: stopped before {d}. Free some space and run the same command again.')
    for d, rows in todo:
        room(d)
        try: flat[d] = nights.pixel_flat(d, rows[0], work, S.cache, S.log, raw=S.raw, keep_raw=keep_raw)
        except hires.FrameError as e: S.log(f'{d}: night left out: {e}'); nights.give_up(out, d, rows, str(e)); keep_raw or nights.discard(S.raw, rows)
    todo = [x for x in todo if x[0] in flat]; X = jobs.frames(((r, nights.flat_file(work, flat[d]), S.raw, S.info, atlas_file(S.cache), None, activity) for d, rows in todo for r in rows), njobs, max(1, int(max_raw_gb * 1000 / FRAME_MB)) if max_raw_gb else None)
    for i, (d, rows) in enumerate(todo):
        room(d); S.log(f'night {i + 1} of {len(todo)}: {d}, {len(rows)} exposures'); nights.finish(S.info, d, rows, [next(X) for _ in rows], out, flat[d], S.log)
        if not keep_raw: nights.discard(S.raw, rows)


def observations(S, per_exposure=False, midpoint='flux'):
    f = sorted(glob.glob(S.path('nights', '*_*.npz')))
    if rules.frozen() and not per_exposure: f = [x for x in f if x.endswith('_0.npz')]      # one velocity per date: the first group of exposures
    if not f: raise FileNotFoundError(f'no extracted nights in {S.path("nights")}: run `iodine-c extract` first')
    return [o for x in f for o in nights.load(x, per_exposure, midpoint)]


# ---------------------------------------------------------------- template
HOT_HOURS = 2.0      # default window; a longer one is a choice of the user (--hot-hours), because the instrument profile drifts during a night


def hot_candidates(listing, frame, hours=None, n=6, same_slit=None):
    """Iodine exposures of hot stars near a template exposure. Keck observers take them just before and after; they are named by HR number.
    Same slit, so the same instrument profile: with the rules `next`, and always when `hours` is given."""
    if same_slit is None: same_slit = not rules.frozen() or hours is not None
    ut = lambda r: float(r['koaid'][12:]); C = [r for r in listing if r['koaimtyp'] == 'object' and r['iodin'].upper().startswith('T') and not archive.supported(r) and archive.key(r['targname']).startswith('HR')
                                                 and abs(ut(r) - ut(frame)) < 3600 * (hours or HOT_HOURS) and abs(archive.num(r['echangl']) - archive.num(frame['echangl'])) < 2.6e-4 and (not same_slit or r['deckname'] == frame['deckname'])]
    return sorted(C, key=lambda r: abs(ut(r) - ut(frame)))[:n]


def choose_hot(listing, frame, hours=None, log=lambda m: None):
    """hot_candidates, or a FrameError that says what there is instead. Hot stars of another slit, which the default rules allow, are reported."""
    slit = frame['deckname']; H = hot_candidates(listing, frame, hours); other = sorted({r['deckname'] for r in H} - {slit})
    if other: log(f"WARNING: hot stars through other slits ({', '.join(other)}) than the star ({slit}) are used: the instrument profile, and with it the template, may be wrong. --hot-hours {hours or HOT_HOURS:g} allows only the same slit")
    if H: return H
    w = hours or HOT_HOURS; off = lambda r: abs(float(r['koaid'][12:]) - float(frame['koaid'][12:])) / 3600; far = hot_candidates(listing, frame, 24, 1, True); wrong = sorted({r['deckname'] for r in hot_candidates(listing, frame, w, 99, False)} - {slit}); why = f'no hot star was observed through iodine near the template exposures (within {w:g} h, slit {slit})'
    if wrong: why += f"; only through other slits ({', '.join(wrong)}), which have another instrument profile than {slit}"
    if far: why += f'; the nearest one with the same slit is {off(far[0]):.1f} h away: --hot-hours allows a longer window, at the price of a less certain instrument profile'
    raise hires.FrameError(why)


def make_template(S, P, date=None, keep_raw=False, file=None, njobs=1, hot_hours=None):
    """Tries the template nights, narrow slits first, then by light collected, until one works with a sharp instrument profile. file: use this template.npz."""
    if file: newtemplate.load(file); shutil.copy(file, S.path('template.npz'))
    if os.path.exists(S.path('template.npz')):
        t = newtemplate.load(S.path('template.npz')); out = set(t[1].get('star_frames', [])) - {r['koaid'] for d in P['template_nights'].values() for r in d}
        if out and not file: S.log(f"WARNING: the template of {t[1].get('night')} in this folder uses exposures that the present choice leaves out ({', '.join(sorted(out))}). Use --fresh to make a new one")
        if hot_hours is not None and not file and t[1].get('hot_hours') != hot_hours: S.log('WARNING: the template in this folder was made without this --hot-hours. Use --fresh to make a new one')
        return t
    A = atlas(S.cache); af = atlas_file(S.cache); work = os.path.join(S.cache, 'work'); T = P['template_nights']; slit = lambda d: {'B1': 0, 'B2': 0, 'B3': 0, 'B4': 1, 'B5': 1}.get(T[d][0]['deckname'], 1 if T[d][0]['deckname'][:1] == 'C' else 2)      # narrow slits first: a sharper spectrum
    order = [date] if date else sorted(T, key=lambda d: (slit(d), -sum(archive.num(r['sig2nois'], 0) ** 2 for r in T[d][:8])))
    if rules.frozen() and not date: order = sorted(T, key=lambda d: -sum(archive.num(r['sig2nois'], 0) ** 2 for r in T[d][:8]))[:4]      # most light first, four tries
    else: order = order if date else [d for d in order if sum(archive.num(r['sig2nois'], 0) ** 2 for r in T[d][:8]) > 900] or order      # skip nights with next to no light (S/N 30)
    if not order: raise Unusable(f"{S.info['name']}: KOA has no public exposure without iodine in this set-up, so no template can be made. Give one with --template.")
    why = {}; best = None
    for d in order[:6]:
        try:
            if d not in T: raise hires.FrameError('no exposure without iodine on this date')
            rows = T[d][:5]; hot = choose_hot(archive.night(d, S.cache), rows[len(rows) // 2], hot_hours, S.log)
            S.log(f'template: {d}, {len(rows)} exposures without iodine, {len(hot)} of hot stars'); pf = nights.flat_file(work, nights.pixel_flat(d, rows[0], work, S.cache, S.log, raw=S.raw, keep_raw=keep_raw)); H = []; F = []
            for r, x in zip(hot, jobs.frames([(r, pf, S.raw, S.info, af, None, False, keep_raw) for r in hot], njobs)):
                if isinstance(x, str): S.log(f"{r['koaid']}: {x}"); continue
                S.log(f"{r['koaid']} {r['targname']}: iodine correlation {x['corr']:.2f}, S/N {x['snr']:.0f}")
                if x['corr'] > 0.8 and x['snr'] > 80 and x['saturated'] < 0.02: H.append(x)
            if not H: raise hires.FrameError('the hot-star exposures are not usable')
            near = lambda r: {k: v for k, v in min(H, key=lambda h: abs(float(h['koaid'][12:]) - float(r['koaid'][12:]))).items() if k in ('trace', 'wave', 'shift_px', 'coef')}
            for r, x in zip(rows, jobs.frames([(r, pf, S.raw, S.info, None, near(r), False, keep_raw) for r in rows], njobs)): S.log(f"{r['koaid']}: {x}") if isinstance(x, str) else F.append(x)
            if not keep_raw: nights.discard(S.raw, [*hot, *rows])
            part = [g['partial_bytes'] for g in F + H if g['partial_bytes']]
            if part: S.log(f'template: {len(part)} of {len(F + H)} frames fetched as partial files, up to the end of the green CCD ({sum(part) / 1e6:.0f} MB)')
            F = [f for f in F if f['saturated'] < 0.05]
            if not F: raise hires.FrameError('no usable exposure without iodine')
            add = lambda G: data.Obs.from_arrays(np.sum([g['flux'].astype(float) for g in G], 0), np.sqrt(np.sum([g['err'].astype(float) ** 2 for g in G], 0)), np.mean([g['wave'] for g in G], 0), np.mean([g['jd'] for g in G]), np.mean([g['bvc'] for g in G]))
            star = add(F); hs = add(H); np.savez_compressed(S.path(f'template_spectra_{d}.npz'), **{k + '_' + a: np.asarray(getattr(o, a), np.float64 if a == 'wave' else np.float32) for k, o in (('star', star), ('hot', hs)) for a in ('flux', 'err', 'wave')}, star_bvc=star.bvc, star_jd=star.jd, deck=[r['deckname'] for r in rows[:1] + hot[:1]]); tem, q = newtemplate.make(hs, star, A, S.info['rv0'] - star.bvc)
            c = q['line_content'] = newtemplate.line_content(tem)
            if c < 0.02: raise Unusable(f"{S.info['name']} has almost no sharp spectral lines (line content {c:.3f}, at least 0.02 needed): it is too hot or spins too fast (above about 50 km/s) for this method")
            if c < 0.045: S.log(f"WARNING: weak or broad spectral lines (line content {c:.3f}): expect velocity errors several times larger than for a slowly rotating solar-type star")
            q.update(night=d, star_frames=[f['koaid'] for f in F], hot_frames=[h['koaid'] for h in H], slit=rows[0]['deckname'], hot_slits=sorted({h['deck'] for h in H}), hot_hours=hot_hours, snr=float(np.sqrt(sum(f['snr'] ** 2 for f in F))), snr_hot=float(np.sqrt(sum(h['snr'] ** 2 for h in H))), sha256={g['koaid']: g['sha256'] for g in F + H})
            S.log(f"template made: S/N {q['snr']:.0f}, hot star S/N {q['snr_hot']:.0f}, fit residual {100 * q['hot_rms']:.2f}%, instrument profile {q['lsf_fwhm_px']:.2f} px wide")
            if best is None or q['lsf_fwhm_px'] < best[1]['lsf_fwhm_px']: best = (tem, q)
            if q['lsf_fwhm_px'] <= 4 or date or rules.frozen(): break
            S.log('that is a wide slit; trying another night')
        except hires.FrameError as e: why[d] = str(e); S.log(f'template from {d} not possible: {e}')
    if best:
        newtemplate.save(S.path('template.npz'), best[0], **best[1]); os.replace(S.path(f"template_spectra_{best[1]['night']}.npz"), S.path('template_spectra.npz')); [os.remove(f) for f in glob.glob(S.path('template_spectra_*.npz'))]; S.log(f"template from {best[1]['night']} is used"); return best
    raise Unusable('no template could be made: ' + '; '.join(f'{d}: {e}' for d, e in why.items()))


def sha(path): return hashlib.sha256(open(path, 'rb').read()).hexdigest()


# ---------------------------------------------------------------- fit and combine
def get_profile(S, O=None, tem=None, choice=None):
    """The star's profile: `choice` ('v2', or a file) if given, else profile.json, else made by the chooser and written."""
    from . import profile
    f = S.path('profile.json')
    if choice == 'v2': p = profile.v2(S.info['name']); profile.save(p, f); return p
    if choice: p = profile.load(choice); p['star'] = S.info['name']; profile.save(p, f); return p
    if os.path.exists(f): return profile.load(f)
    m = {}
    if O: b = [o.bvc for o in O]; m = dict(nights=len(O), snr=round(float(np.median([np.nanmedian(o.flux / o.err) for o in O])), 1), barycentric_range_kms=round(float(np.ptp(b)) / 1000, 2))
    if tem is not None: m['line_content'] = round(newtemplate.line_content(tem), 4)
    p = profile.choose(S.info['name'], m); profile.save(p, f); return p


def _fold(S, O, prof, tem, kind, start=None):
    h = hashlib.sha256(json.dumps([prof['checksum'], *([start] if start and any(start) else []), [[o.night, o.ids, round(o.jd, 7)] for o in O], hashlib.sha256(tem.flux.tobytes()).hexdigest()]).encode()).hexdigest()[:12]; return S.path('fits', kind + '_' + h)


def do_fit(S, choice=None, cores=1, per_exposure=False, midpoint=None):
    """Fits all nights; a rerun with the same nights, template and profile reads the stored results."""
    from . import fit, profile
    midpoint = midpoint or ('geometric' if choice == 'v2' else 'flux'); O = observations(S, per_exposure, midpoint)
    if not os.path.exists(S.path('template.npz')): raise FileNotFoundError('no template yet: run `iodine-c extract` first (it also makes the template)')
    tem, _ = newtemplate.load(S.path('template.npz')); prof = get_profile(S, O, tem, choice); n, o = profile.options(prof); kind = 'exposure' if per_exposure else 'night'; fit.search(O, tem, atlas(S.cache)); start = fit.starts(O); folder = _fold(S, O, prof, tem, kind, start); o.pop('nthreads', None)
    for d in glob.glob(S.path('fits', kind + '_*')):
        if d != folder: shutil.rmtree(d)      # results of other nights or settings
    R, T = fit.chain(O, tem, atlas(S.cache), n, folder, S.log, cores, start, **o); return O, R, tem, T, prof


NIGHT = ('bjd_tdb', 'rv_ms', 'err_ms', 'err_photon_ms', 'n_chunks', 'chi2', 'snr', 'flags', 'frames')


def write_csv(path, rows, columns):
    with open(path + '.tmp', 'w', newline='') as f: w = csv.writer(f); w.writerow(columns); [w.writerow(['' if isinstance(x, float) and not np.isfinite(x) else x for x in r]) for r in rows]
    os.replace(path + '.tmp', path)


def read_csv(path):
    """Columns of one of our CSV files; numbers as arrays (empty = NaN), other columns as lists of text."""
    R = list(csv.DictReader(open(path))); out = {}
    for k in (R[0] if R else []):
        v = [r[k] for r in R]
        try: out[k] = np.array([float(x) if x != '' else np.nan for x in v])
        except ValueError: out[k] = v
    return out


def do_combine(S, choice=None, cores=1, per_exposure=False, midpoint=None):
    """night.csv, activity.csv and chunks.npz from the fits; with per_exposure=True exposure.csv, exposure_activity.csv and exposure_chunks.npz."""
    from . import activity, fit, flags
    O, R, tem, T, prof = do_fit(S, choice, cores, per_exposure, midpoint); pre = 'exposure_' if per_exposure else ''; main = 'exposure.csv' if per_exposure else 'night.csv'; L = fit.lost(R, O, tem); drop = not rules.frozen(); v = fit.velocities(R, O, tem, S.info, prof['base'], per_exposure or drop, L if drop else None); fl = []
    if L.any(): S.log(f"WARNING: {', '.join(o.night for o, x in zip(O, L) if x)}: {flags.TEXT['lost_shift' if drop else 'check_shift'][0]}")
    for i, o in enumerate(O):
        use = set(o.ids); f = sorted({x for q in o.frames if q['koaid'] in use for x in q['flags']}); fl.append(f + (['check_pieces'] if v['torn'][i] and v['ok'][i] else []) + ([('lost_shift' if drop else 'check_shift')] if L[i] else []) + ([] if v['ok'][i] or drop and L[i] else ['inconsistent' if v['torn'][i] else 'few_chunks']))
    snr = [float(np.nanmedian(np.where(o.good, o.flux / o.err, np.nan))) for o in O]
    rows = [(f"{v['bjd'][i]:.6f}", *(round(float(v[k][i]), 3) for k in ('rv', 'err', 'err_photon')), int(v['n_chunks'][i]), round(float(v['chi2'][i]), 3), round(snr[i], 1), ' '.join(fl[i]), ' '.join(o.ids)) for i, o in enumerate(O)]
    write_csv(S.path(main), [r + (o.midpoint,) for r, o in zip(rows, O)] if per_exposure else rows, NIGHT + (('midpoint',) if per_exposure else ()))
    act = activity.nightly(O, R, v, tem, S.info); cols = [k for k in act]; write_csv(S.path(pre + 'activity.csv'), list(zip([f'{b:.6f}' for b in v['bjd']], *[[float(f'{x:.6g}') for x in act[k]] for k in cols])), ['bjd_tdb'] + cols)
    p = np.array([r['p'] for r in R]); from .core import IOD, LSF; shape = lsf_moments(p[:, :, LSF:], prof)
    np.savez_compressed(S.path(pre + 'chunks.npz'), schema=SCHEMA, night=[o.night for o in O], bjd_tdb=v['bjd'], velocity=(v['V'] + fit.moved(R, O, tem)[:, None]).astype(np.float32), offset=v['off'].astype(np.float32), scatter=v['sig'].astype(np.float32), weight=v['W'].astype(np.float32), wavelength=tem.w0, order=tem.order,
                        pixel=R[0]['mid'], chi2=np.array([1 / r['photon'] ** 2 for r in R], np.float32), residual=np.array([r['rms'] for r in R], np.float32), iodine_depth=p[:, :, IOD].astype(np.float32), **{'lsf_' + k: x.astype(np.float32) for k, x in shape.items()})
    json.dump(dict(schema=SCHEMA, science=rules.name(), star=S.info, made=time.strftime('%FT%TZ', time.gmtime()), velocity_frame='barycentric: the motion of the Earth is removed; the mean of the series (version 2 settings: the median) is subtracted (rv_absolute_ms, good to a few hundred m/s)', rv_absolute_ms=v['rv_absolute'], err_scale=v['err_scale'], half_split_ms=v['half_split'], profile_checksum=prof['checksum'], wide_search=[dict(night=o.night, shift_ms=round(o.search['shift']), height=round(o.search['height'], 1), second=round(o.search['second'], 2)) for o in O], files={k: sha(S.path(k)) for k in (main, pre + 'activity.csv', pre + 'chunks.npz', 'template.npz', 'profile.json')}, midpoints={k: sum(o.midpoint == k for o in O) for k in ('flux-weighted', 'geometric', 'geometric-refused', 'mixed')}, versions=versions()), open(S.path(pre + 'result.json'), 'w'), indent=1)
    ref = sum(q.get('midpoint') == 'geometric-refused' for o in O for q in o.frames if q['koaid'] in o.ids)
    if ref and midpoint != 'geometric' and choice != 'v2': S.log(f'{ref} exposures: the exposure-meter midpoint was impossible or far from the middle, so half the exposure time is used')
    ok = v['ok']; S.log(f"{S.info['name']}: {ok.sum()} {'exposures' if per_exposure else 'nights'}, barycentric velocities, scatter {np.nanstd(v['rv']):.2f} m/s, median error {np.median(v['err'][ok]):.2f} m/s (photon noise alone {np.median(v['err_photon'][ok]):.2f}) -> {S.path(main)}"); return v


def lsf_moments(P, prof):
    """Centroid, width (standard deviation) and skewness of the fitted instrument profile, in pixels."""
    from . import core, profile
    n, nc, k = P.shape; l = tuple(profile.options(prof)[1]['lsf']); a = np.array([-1.0, 1.0]); m = core.Model(a, a, l); L = np.zeros((n, nc, len(m.x)))
    for i in range(n):
        for c in range(nc): L[i, c] = m.lsf_eval(P[i, c]) if np.isfinite(P[i, c]).all() else np.nan
    L = L / L.sum(2, keepdims=True); mu = L @ m.x; d = m.x - mu[..., None]; s = np.sqrt(np.clip((L * d ** 2).sum(2), 1e-9, None)); return dict(centre=mu, width=s, skew=(L * d ** 3).sum(2) / s ** 3)


def versions():
    import platform, importlib.metadata as M
    out = dict(python=platform.python_version(), machine=platform.machine())
    for k in ('iodine-c', 'numpy', 'scipy', 'astropy', 'barycorrpy'):
        try: out[k] = M.version(k)
        except M.PackageNotFoundError: out[k] = 'source tree' if k == 'iodine-c' else 'missing'
    src = os.path.join(os.path.dirname(os.path.abspath(__file__))); h = hashlib.sha256()
    for f in sorted(glob.glob(os.path.join(src, '*.py')) + glob.glob(os.path.join(src, '*.json'))): h.update(open(f, 'rb').read())
    out['code_sha256'] = h.hexdigest(); return out


# ---------------------------------------------------------------- planets
def do_planets(S, mstar=None, nmax=2, tell=True, reuse=False):
    """planets.json: periodogram peaks, orbits, warnings, detection limits. Nights with too few pieces are not used."""
    from . import activity, planets as PL
    N = read_csv(S.path('night.csv')); A = read_csv(S.path('activity.csv')); ok = np.isfinite(N['rv_ms']); t, v, e = (N[k][ok] for k in ('bjd_tdb', 'rv_ms', 'err_ms'))
    if len(t) < 8: r = dict(nights=len(t), note='fewer than 8 nights: no period search'); json.dump(r, open(S.path('planets.json'), 'w'), indent=1); S.log(r['note']); return r
    act = {k: (x[ok], s[ok]) for k, (x, s) in activity.table({k: np.asarray(a) for k, a in A.items()}).items()}; rot = PL.rotation_hint(t, {k: act[k] for k in ('S index (Ca II)', 'H-alpha index') if k in act}); Z = PL.search(t, v, e, nmax)
    F = Z['fit']; P = F['planets'] if F else []; out = []
    for i, p in enumerate(P):
        q = {k: float(x) for k, x in p.items()}; others = v - PL.model(t, F['params'], F['n'], False, F['t0']) + PL.orbit(t, *F['params'][5 * i:5 * i + 5]); q['fap'] = Z['steps'][i]['fap']; q['measured'] = PL.covered(p['P'], t)
        q['cautions'] = PL.cautions(p['P'], t, others, act, [b['P'] for j, b in enumerate(P) if j != i], rot[0] if rot and rot[1] < 0.01 else None)
        if mstar and q['measured']: q['msini_earth'] = float(PL.msini(p['P'], p['K'], p['e'], mstar))
        out.append(q)
    resid = F['resid'] if F else v; per, K, _ = PL.limits(t, resid, e)
    r = dict(nights=len(t), planets=out, note=Z['note'], jitter=float(F['jitter']) if F else PL.jitter(v, e), rms=float(np.std(v)), rms_residual=float(np.std(resid)), next_peak=dict(P=float(Z['steps'][-1]['period']), fap=Z['steps'][-1]['fap']) if len(Z['steps']) > len(out) else None,
             rotation=dict(P=rot[0], fap=rot[1], indicator=rot[2]) if rot else None, limits=dict(period=[float(x) for x in per], K=[float(x) for x in K]), params=[float(x) for x in F['params']] if F else [], t0=float(F['t0']) if F else 0.0, mstar=mstar)
    json.dump(r, open(S.path('planets.json'), 'w'), indent=1)
    if tell:
        for q in out:
            if not PL.covered(q['P'], t): S.log(f"slow change: takes too long for the {np.ptp(t):.0f} d covered; its period, amplitude and mass are not measured and must not be used"); [S.log('   caution: ' + c) for c in q['cautions'][1:]]; continue
            S.log(f"signal: P {q['P']:.4f} +- {q['P_err']:.4f} d, K {q['K']:.2f} +- {q['K_err']:.2f} m/s, e {q['e']:.2f}, false-alarm probability {q['fap']:.2g}" + (f", M sin i {q['msini_earth']:.1f} Earth masses" if mstar else '')); [S.log('   caution: ' + c) for c in q['cautions']]
        if not out: S.log(f"no significant period (best: {Z['steps'][0]['period']:.2f} d, false-alarm probability {Z['steps'][0]['fap']:.2g})")
    return r
