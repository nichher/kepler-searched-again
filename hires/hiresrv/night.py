"""Per-night processing: KOA night listing -> choose matching calibrations -> download ->
PypeIt calibrations (det 2) -> extract requested frames -> delete raw frames.
Every step is resumable (skips outputs that already exist)."""
import os, csv, json, shutil, subprocess, sys, time
import numpy as np
from . import koa

HERE = os.path.dirname(os.path.abspath(__file__))


def _num(x):
    try:
        return float(x)
    except Exception:
        return np.nan


def choose_calibs(listing, sci_ids, nflat=4, narc=2):
    """Pick ThAr arcs and quartz flats with the same echelle/cross-disperser angles as the science."""
    rows = {r['koaid'].replace('.fits', ''): r for r in listing}
    sci = [rows[k] for k in sci_ids if k in rows]
    if not sci:
        raise ValueError('science frames not in night listing')
    ech = np.median([_num(r['echangl']) for r in sci]); xd = np.median([_num(r['xdangl']) for r in sci])
    # One HIRES echelle-angle encoder step (4.2e-5 deg) moves the spectrum by only ~0.06 px
    # (dlambda/lambda = dtheta/tan(theta_B), theta_B ~ 70 deg), so calibrations within a few steps are
    # used; pyodine fits the wavelength of every chunk anyway. Closest settings are preferred.
    def dist(r):
        return abs(_num(r['echangl']) - ech) / 4.2e-5 + abs(_num(r['xdangl']) - xd) / 5e-4
    def same(r):
        return abs(_num(r['echangl']) - ech) < 2.6e-4 and abs(_num(r['xdangl']) - xd) < 2.6e-3
    arcs = [r for r in listing if r['koaimtyp'] == 'arclamp' and same(r) and str(r['iodin']).upper().startswith('F')]
    flats = [r for r in listing if r['koaimtyp'] == 'flatlamp' and same(r) and str(r['iodin']).upper().startswith('F')
             and r['deckname'] not in ('undefined', '', 'D5', 'E1', 'E2', 'E3', 'E4', 'E5')
             and 0.5 <= _num(r['elaptime']) <= 30]
    # prefer the closest angles, then arcs with a short slit (B-series) and the longest exposure
    arcs.sort(key=lambda r: (round(dist(r), 1), r['deckname'][0] != 'B', -_num(r['elaptime'])))
    if flats:
        dmin = min(round(dist(r), 1) for r in flats)
        flats = [r for r in flats if round(dist(r), 1) == dmin]
    decks = {}
    for r in flats:
        decks.setdefault(r['deckname'], []).append(r)
    fl = max(decks.values(), key=len) if decks else []
    # one contiguous sequence (frames < 3 min apart), the longest one; then its middle (avoid warm-up)
    fl.sort(key=lambda r: r['koaid'])
    seqs, cur = [], []
    for r in fl:
        if cur and int(r['koaid'][12:17]) - int(cur[-1]['koaid'][12:17]) > 180:
            seqs.append(cur); cur = []
        cur.append(r)
    if cur:
        seqs.append(cur)
    fl = max(seqs, key=len) if seqs else []
    # take flats from the middle of the sequence (avoid warm-up)
    mid = len(fl) // 2
    fl = fl[max(0, mid - nflat // 2): max(0, mid - nflat // 2) + nflat]
    return [r['koaid'].replace('.fits', '') for r in arcs[:narc]], [r['koaid'].replace('.fits', '') for r in fl]


def find_donor(night, ang, root, max_days=3):
    """A night within max_days that has its own (not borrowed) calibrations incl. the flat, at identical angles."""
    from datetime import date
    d0 = date(int(night[:4]), int(night[4:6]), int(night[6:]))
    best = None
    for d in sorted(os.listdir(os.path.join(root, 'pypeit'))):
        sj = os.path.join(root, 'pypeit', d, 'setup.json')
        cd = os.path.join(root, 'pypeit', d, 'Calibrations')
        if d == night or not os.path.exists(sj) or os.path.islink(cd) or not any(f.startswith('Flat') for f in os.listdir(cd)):
            continue
        s = json.load(open(sj))
        if 'borrowed_from' in s or abs(s['ech'] - ang[0]) > 1e-6 or abs(s['xd'] - ang[1]) > 1e-6:
            continue
        dd = abs((date(int(d[:4]), int(d[4:6]), int(d[6:])) - d0).days)
        if dd <= max_days and (best is None or dd < best[0]):
            best = (dd, d)
    return best[1] if best else None


def process_night(night, sci_ids, root, keep_raw=False, python=sys.executable, log=print, borrow_ok=True):
    """night: 'YYYYMMDD'; sci_ids: list of KOAIDs (HI.YYYYMMDD.NNNNN). Returns list of extracted files."""
    raw = os.path.join(root, 'raw', night)
    pyp = os.path.join(root, 'pypeit', night)
    ext = os.path.join(root, 'ext', night)
    os.makedirs(ext, exist_ok=True)
    todo = [k for k in sci_ids if not os.path.exists(os.path.join(ext, k + '.fits'))]
    if not todo:
        return [os.path.join(ext, k + '.fits') for k in sci_ids]
    listing = koa.night_listing(night, os.path.join(root, 'tap'))
    calib_dir = os.path.join(pyp, 'Calibrations')
    done_flag = os.path.join(pyp, 'CALIBS_OK')
    rows = {r['koaid']: r for r in listing}
    sci_ang = [(_num(rows[k]['echangl']), _num(rows[k]['xdangl'])) for k in sci_ids if k in rows]
    if not os.path.exists(done_flag) and sci_ang and borrow_ok:
        donor = find_donor(night, sci_ang[0], root)
        if donor:
            os.makedirs(pyp, exist_ok=True)
            if os.path.isdir(calib_dir) and not os.path.islink(calib_dir):
                shutil.rmtree(calib_dir)
            if not os.path.exists(calib_dir):
                os.symlink(os.path.join(root, 'pypeit', donor, 'Calibrations'), calib_dir)
            json.dump(dict(ech=sci_ang[0][0], xd=sci_ang[0][1], borrowed_from=donor), open(os.path.join(pyp, 'setup.json'), 'w'))
            open(done_flag, 'w').write(f'borrowed {donor}\n')
            log(f'{night}: full calibration set borrowed from {donor} (identical echelle/XD angles)')
    if not os.path.exists(done_flag):
        arcs, flats, listing = plan_calibs(night, sci_ids, listing, root, log)
        log(f'{night}: arcs {arcs} flats {flats}')
        if not arcs or len(flats) < 3:
            raise RuntimeError(f'{night}: no matching calibrations (arcs={len(arcs)}, flats={len(flats)})')
        koa.download(arcs + flats + [todo[0]], raw, listing)
        if os.path.isdir(calib_dir):          # partial products of an interrupted run
            shutil.rmtree(calib_dir)
        write_pypeit(raw, pyp, [todo[0]], arcs, flats)
        t = time.time()
        with open(os.path.join(pyp, 'run.log'), 'w') as fo:
            r = subprocess.run([os.path.join(os.path.dirname(python), 'run_pypeit'), 'night.pypeit', '-o', '-c'],
                               cwd=pyp, stdout=fo, stderr=subprocess.STDOUT)
        need = ['Slits', 'Flat', 'WaveCalib']
        ok = all(any(f.startswith(n) for f in os.listdir(calib_dir)) for n in need) if os.path.isdir(calib_dir) else False
        if r.returncode != 0 or not ok:
            raise RuntimeError(f'{night}: PypeIt calibration failed (see {pyp}/run.log)')
        wave_qa(calib_dir, os.path.join(pyp, 'wave_residuals.json'))
        calib_sanity(calib_dir)
        open(done_flag, 'w').write(f'{time.time() - t:.0f} s\n')
        if sci_ang:
            json.dump(dict(ech=sci_ang[0][0], xd=sci_ang[0][1]), open(os.path.join(pyp, 'setup.json'), 'w'))
        if not keep_raw:
            for k in arcs + flats:
                p = os.path.join(raw, k + '.fits')
                if os.path.exists(p):
                    os.remove(p)
    from .extract import extract_frame
    out = []
    for k in sci_ids:
        dst = os.path.join(ext, k + '.fits')
        if not os.path.exists(dst):
            koa.download([k], raw, listing)
            try:
                r = extract_frame(os.path.join(raw, k + '.fits'), calib_dir, dst)
                log(f'{night} {k} snr(med)={np.median(r["snr"]):.0f}')
            except Exception as e:
                log(f'{night} {k} EXTRACTION FAILED: {e}')
            if not keep_raw and os.path.exists(os.path.join(raw, k + '.fits')):
                os.remove(os.path.join(raw, k + '.fits'))
        if os.path.exists(dst):
            out.append(dst)
    return out


def plan_calibs(night, sci_ids, listing, root, log=print):
    """Arcs and flats for a night (borrowing from a neighbouring night if needed)."""
    arcs, flats = choose_calibs(listing, sci_ids)
    cal_listing = list(listing)
    if not arcs or len(flats) < 3:
        # CPS sometimes skips the quartz/ThAr sequence; borrow from the nearest night with the same setup
        from datetime import date, timedelta
        d0 = date(int(night[:4]), int(night[4:6]), int(night[6:]))
        for dd in (1, -1, 2, -2, 3, -3):
            nb = (d0 + timedelta(days=dd)).strftime('%Y%m%d')
            lb = koa.night_listing(nb, os.path.join(root, 'tap'))
            sci_rows = [r for r in listing if r['koaid'] in sci_ids]
            a2, f2 = choose_calibs(lb + sci_rows, sci_ids)
            a2 = [k for k in a2 if k[3:11] == nb]; f2 = [k for k in f2 if k[3:11] == nb]
            if len(flats) < 3 and len(f2) >= 3:
                flats = f2; cal_listing += lb; log(f'{night}: flats borrowed from {nb}')
            if not arcs and a2:
                arcs = a2; cal_listing += lb; log(f'{night}: arcs borrowed from {nb}')
            if arcs and len(flats) >= 3:
                break
        listing = cal_listing
    return arcs, flats, listing


def write_pypeit(raw, out, sci, arc, flt):
    """One merged PypeIt file, det 2 only, all frames in one calibration group."""
    os.makedirs(out, exist_ok=True)
    rows = [(k, 'arc,tilt') for k in arc] + [(k, 'pixelflat,illumflat,trace') for k in flt] + [(k, 'science') for k in sci]
    txt = """[rdx]
    spectrograph = keck_hires
    detnum = 2
[baseprocess]
    use_biasimage = False
[calibrations]
    [[wavelengths]]
        bad_orders_maxfrac = 0.5
        ech_separate_2d = False
        refframe = observed
    [[tilts]]
        tracethresh = 30
        spat_order = 2
        spec_order = 4

setup read
Setup A:
  binning: 1,3
  dispname: RED
setup end

data read
 path %s
filename | frametype | calib | comb_id
""" % os.path.abspath(raw)
    for i, (k, t) in enumerate(rows):
        txt += f"{k}.fits | {t} | 0 | {i + 1 if t == 'science' else -1}\n"
    txt += "data end\n"
    open(os.path.join(out, 'night.pypeit'), 'w').write(txt)


def wave_qa(calib_dir, out_json):
    """Store per-order ThAr fit RMS (pixels) and number of lines."""
    from astropy.io import fits
    import glob
    f = glob.glob(os.path.join(calib_dir, 'WaveCalib_*_DET02.fits'))[0]
    res = {}
    with fits.open(f) as h:
        orders = h['ECH_ORDERS'].data
        spat = h['SPAT_IDS'].data
        for o, s in zip(orders, spat):
            name = f'SPAT_ID-{s}_WAVEFIT'
            if name in h and h[name].data is not None and len(h[name].data):
                d = h[name].data
                pf = h[f'SPAT_ID-{s}_PYPEITFIT'].data
                try:
                    from pypeit.core import fitting
                    gpm = np.asarray(pf['gpm'][0]).astype(bool)
                    xv = np.asarray(pf['xval'][0]); yv = np.asarray(pf['yval'][0])
                    rms_A = None
                except Exception:
                    gpm = None
                res[int(o)] = dict(nlines=int(np.sum(gpm)) if gpm is not None else None)
    # RMS in pixels from the PypeIt log is also recorded by grep below
    log = os.path.join(os.path.dirname(calib_dir), 'run.log')
    rms = []
    if os.path.exists(log):
        for line in open(log, errors='replace'):
            if 'RMS of the final wavelength fit' in line:
                try:
                    rms.append(float(line.split(':')[-1].split()[0]))
                except Exception:
                    pass
    json.dump(dict(orders=res, rms_pix_per_order_fit=rms), open(out_json, 'w'), indent=1)


def calib_sanity(calib_dir):
    """Reject calibrations whose wavelength image or flat is clearly wrong."""
    from astropy.io import fits
    import glob
    f = glob.glob(os.path.join(calib_dir, 'Flat_*_DET02.fits'))[0]
    with fits.open(f) as h:
        bpm = h['PIXELFLAT_BPM'].data
        wimg = h['PIXELFLAT_WAVEIMG'].data
    good = wimg[wimg > 0]
    if good.size == 0 or not (4900 < np.percentile(good, 5) < 5300 and 6100 < np.percentile(good, 95) < 6600):
        raise RuntimeError(f'wavelength image out of range: {np.percentile(good, [5, 95]) if good.size else None}')
    if np.mean(bpm != 0) > 0.75:
        raise RuntimeError(f'flat: {np.mean(bpm != 0):.0%} of slits flagged bad')
