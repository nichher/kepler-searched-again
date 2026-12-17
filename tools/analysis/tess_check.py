"""TESS cross-check of Kepler candidates (second check after the published-paper search).

For each candidate (kic, period_d, epoch_mjd, duration_h, depth_ppm):
  1. find its TIC id (MAST TIC, by KIC number, else the nearest TIC star within 3 arcsec of the KIC position)
     and look it up in the TOI catalog (ExoFOP csv): same TIC, period within 1% or a small-integer ratio;
  2. read the TESS light curves (SPOC 120 s first, then TESS-SPOC / QLP full-frame curves), flatten them and
     measure the box depth at the Kepler ephemeris carried forward to TESS times, and at the best phase near
     it (the Kepler period error grows over ~10 years, so a small phase / period scan is allowed);
  3. label it:
       TOI match         a TOI on the same TIC at the same period (or a harmonic)
       TESS-silent       no TESS curve, fewer than 2 transits covered, or the dip would be under SNR 7 in TESS
       TESS-consistent   expected SNR >= 7 and TESS shows a dip >= 3 sigma, 1/3 to 3 times the expected depth
       TESS-contradicts  expected SNR >= 7 and TESS shows no dip (< 3 sigma) at the carried-forward phase,
                         nor at the best phase in the allowed window
       TESS-unclear      anything else (a dip that is far too deep or too shallow, or found only away from the
                         predicted phase); say why in the note column
CPU only, free MAST / ExoFOP downloads.  Usage:
  tess_check.py --in candidates.csv --out tess_labels.csv [--shard i/n] [--cache DIR]
The measuring and labelling functions are pure numpy (tests/py/test_tess_check.py); the network parts
import lightkurve / astroquery only when used."""
import argparse, csv, math, os, sys, time
import numpy as np

KEPLER_SPAN_D = 1460.0
BTJD0 = 2457000.0
SNR_MIN = 7.0
SIG_DET = 3.0


def mjd_to_btjd(mjd):
    return mjd + 2400000.5 - BTJD0


def period_sigma(P, dur_h, n_tr, span_d=KEPLER_SPAN_D):
    """Rough 1-sigma error of a Kepler TPS period: ~0.2 of a duration per transit timing over the 4-year span."""
    return 0.2 * (dur_h / 24.0) * P / span_d / math.sqrt(max(n_tr, 1))


def box_depth(t, f, P, t0, dur_d):
    """Depth (fraction, positive = dimming) of a box at (P, t0, dur) and its 1-sigma error; n in-transit points,
    n distinct transits covered.  f is normalised flux (median ~1)."""
    ph = ((t - t0) / P + 0.5) % 1.0 - 0.5
    inn = np.abs(ph * P) < dur_d / 2
    out = (np.abs(ph * P) > dur_d) & (np.abs(ph * P) < 3 * dur_d + 0.5)
    if inn.sum() < 3 or out.sum() < 10:
        return np.nan, np.nan, int(inn.sum()), 0
    sig = 1.4826 * np.median(np.abs(f[out] - np.median(f[out])))
    d = np.median(f[out]) - np.mean(f[inn])
    err = sig / math.sqrt(inn.sum())
    ntr = len(np.unique(np.round((t[inn] - t0) / P)))
    return d, err, int(inn.sum()), ntr


def expected_snr(t, f, P, dur_d, depth):
    """SNR the Kepler depth would have in this TESS curve at any phase: depth / sigma * sqrt(points in transit)."""
    sig = 1.4826 * np.median(np.abs(f - np.median(f)))
    if not np.isfinite(sig) or sig <= 0:
        return 0.0, 0
    n_in = len(t) * dur_d / P
    span_tr = (t.max() - t.min()) / P if len(t) else 0
    # transits actually covered at the given period, any phase: count of distinct cycles with data inside a duration
    return depth / sig * math.sqrt(max(n_in, 0)), span_tr


def scan(t, f, P, t0, dur_d, dt_win, dp_win, n_ph=41, n_p=9):
    """Best box depth significance with t0 in t0 +- dt_win and period in P +- dp_win."""
    best = (-np.inf, np.nan, np.nan, np.nan, P, t0)
    for p in (np.linspace(P - dp_win, P + dp_win, n_p) if dp_win > 0 else [P]):
        for tt in np.linspace(t0 - dt_win, t0 + dt_win, n_ph):
            d, e, n, ntr = box_depth(t, f, p, tt, dur_d)
            if np.isfinite(d) and e > 0 and d / e > best[0]:
                best = (d / e, d, e, ntr, p, tt)
    return best


def label(row):
    """row: dict with toi_match, have_tess, ntr_cov, snr_exp, sig_pred, depth_pred, sig_best, depth_best,
    depth_exp, phase_known.  Returns (label, note)."""
    if row.get('toi_match'):
        return 'TOI match', row['toi_match']
    if not row.get('have_tess'):
        return 'TESS-silent', 'no TESS light curve'
    if row['ntr_cov'] < 2:
        return 'TESS-silent', f"{row['ntr_cov']} transit(s) inside TESS data"
    if not np.isfinite(row['snr_exp']) or row['snr_exp'] < SNR_MIN:
        return 'TESS-silent', f"expected TESS SNR {row['snr_exp']:.1f} < {SNR_MIN:g}"
    de = row['depth_exp']
    for which in ('pred', 'best'):
        s, d = row[f'sig_{which}'], row[f'depth_{which}']
        if np.isfinite(s) and s >= SIG_DET:
            if de / 3 <= d <= 3 * de:
                if which == 'pred' or not row['phase_known']:
                    return 'TESS-consistent', f"dip {d*1e6:.0f} ppm at {s:.1f} sigma ({which} phase), expected {de*1e6:.0f}"
                return 'TESS-unclear', f"dip {d*1e6:.0f} ppm at {s:.1f} sigma only away from the predicted phase"
            return 'TESS-unclear', f"dip {d*1e6:.0f} ppm at {s:.1f} sigma, expected {de*1e6:.0f}"
    sp, sb = row['sig_pred'], row['sig_best']
    if (not np.isfinite(sp) or sp < SIG_DET) and (not np.isfinite(sb) or sb < SIG_DET):
        return 'TESS-contradicts', (f"expected SNR {row['snr_exp']:.1f}, measured {0 if not np.isfinite(sp) else sp:.1f} sigma "
                                    f"(best nearby {0 if not np.isfinite(sb) else sb:.1f})")
    return 'TESS-unclear', 'mixed'


def toi_lookup(tois, tic, P):
    out = []
    for r in tois.get(tic, []):
        try:
            p = float(r['Period (days)'])
        except (ValueError, KeyError):
            p = float('nan')
        tag = f"TOI {r.get('TOI')} {r.get('TFOPWG Disposition') or r.get('TESS Disposition') or ''} P={p:.4f}".strip()
        if np.isfinite(p) and p > 0:
            for n in (1, 2, 3, 4, 5, 1 / 2, 1 / 3, 1 / 4, 1 / 5):
                if abs(P / (p * n) - 1) < 0.01:
                    return tag + (f' (x{n:.3g})' if n != 1 else ''), out
        out.append(tag)
    return '', out


# ---------------- network parts (GitHub runner) ----------------

def load_tois(path):
    import urllib.request
    if not os.path.exists(path):
        url = 'https://exofop.ipac.caltech.edu/tess/download_toi.php?sort=toi&output=csv'
        urllib.request.urlretrieve(url, path)
    tois = {}
    with open(path, newline='') as fh:
        for r in csv.DictReader(fh):
            tois.setdefault(str(r.get('TIC ID', '')).strip(), []).append(r)
    return tois


def kic_to_tic(kic, ra=None, dec=None):
    """TIC id, contamination ratio and Tmag. K2 targets (kic given as 'EPIC <id>') are matched by position:
    the nearest TIC star within 3 arcsec of ra, dec (deg)."""
    from astroquery.mast import Catalogs
    if str(kic).upper().startswith('EPIC'):
        from astropy.coordinates import SkyCoord
        import astropy.units as u
        t = Catalogs.query_region(SkyCoord(float(ra), float(dec), unit='deg'), radius=3 * u.arcsec, catalog='TIC')
        if not len(t):
            return '', 0.0, float('nan')
        t.sort('dstArcSec')
        r = t[0]
        return str(r['ID']), _finite(r['contratio']) if 'contratio' in t.colnames else 0.0, _finite(r['Tmag'], np.nan)
    try:
        t = Catalogs.query_criteria(catalog='Tic', KIC=int(kic))
        if len(t):
            r = t[0]
            return str(r['ID']), _finite(r['contratio']) if 'contratio' in t.colnames else 0.0, _finite(r['Tmag'], np.nan)
    except Exception as e:  # noqa: BLE001
        print(f'  TIC by KIC failed: {e}', file=sys.stderr)
    t = Catalogs.query_object(f'KIC {kic}', radius=3 / 3600, catalog='TIC')
    if not len(t):
        return '', 0.0, float('nan')
    t.sort('dstArcSec')
    r = t[0]
    return str(r['ID']), _finite(r['contratio']) if 'contratio' in t.colnames else 0.0, _finite(r['Tmag'], np.nan)


def tess_curves(tic, cache):
    """Normalised, flattened (t, f, author list) from SPOC 120 s, else TESS-SPOC, else QLP."""
    import lightkurve as lk
    sr = lk.search_lightcurve(f'TIC {tic}', mission='TESS')
    if len(sr) == 0:
        return None
    authors = [str(a) for a in sr.table['author']]
    pick = None
    for want in ('SPOC', 'TESS-SPOC', 'QLP', 'GSFC-ELEANOR-LITE', 'TGLC'):
        idx = [i for i, a in enumerate(authors) if a == want]
        if idx:
            pick = (want, idx)
            break
    if pick is None:
        return None
    want, idx = pick
    if want == 'SPOC':
        idx = [i for i in idx if float(sr.table['exptime'][i]) <= 120] or idx
    ts, fs = [], []
    lcs = sr[idx].download_all(download_dir=cache, quality_bitmask='default')
    for lc in lcs:
        try:
            lc = lc.remove_nans().normalize()
            if 'pdcsap_flux' in lc.colnames:
                lc = lc.select_flux('pdcsap_flux').remove_nans().normalize()
            ts.append(np.asarray(lc.time.value, float))
            fs.append(np.asarray(lc.flux.value, float))
        except Exception as e:  # noqa: BLE001
            print(f'  skip a sector: {e}', file=sys.stderr)
    if not ts:
        return None
    return np.concatenate(ts), np.concatenate(fs), want, len(ts)


def _finite(x, default=0.0):
    try:
        x = float(x)
    except (TypeError, ValueError):
        return default
    return x if np.isfinite(x) else default


def clip(f, depth):
    """Drop single-point outliers: above 1 + 5 sigma, or below 1 - max(8 sigma, 5 x the expected depth)
    (a real dip of the expected depth stays)."""
    sig = 1.4826 * np.median(np.abs(f - np.median(f)))
    lo = 1 - max(8 * sig, 5 * depth)
    return (f < 1 + 5 * sig) & (f > lo)


def flatten(t, f, dur_d):
    """Running median detrend with a window of max(3 durations, 0.75 d), done per contiguous segment."""
    from scipy.ndimage import median_filter
    o = np.argsort(t); t, f = t[o], f[o]
    out = np.empty_like(f)
    gaps = np.where(np.diff(t) > 0.5)[0] + 1
    cad = np.median(np.diff(t)) if len(t) > 1 else 1 / 720
    w = int(max(3 * dur_d, 0.75) / cad) | 1
    for a, b in zip(np.r_[0, gaps], np.r_[gaps, len(t)]):
        seg = f[a:b]
        out[a:b] = seg / median_filter(seg, size=min(w, (len(seg) // 2) * 2 + 1), mode='nearest')
    keep = np.isfinite(out)
    return t[keep], out[keep]


def check(c, tois, cache):
    kic = c['kic']; P = float(c['period_d']); dur_d = float(c['duration_h']) / 24; depth = float(c['depth_ppm']) * 1e-6
    ntr_k = int(float(c.get('n_tr') or 3))
    res = dict(kic=kic, period_d=P, depth_ppm=c['depth_ppm'], tic='', tmag='', toi_match='', other_tois='', tess_source='',
               sectors=0, ntr_cov=0, snr_exp=0.0, depth_exp=depth, sig_pred=np.nan, depth_pred=np.nan,
               sig_best=np.nan, depth_best=np.nan, phase_known=0, have_tess=0)
    tic, contra, tmag = kic_to_tic(kic, c.get('ra'), c.get('dec'))
    res.update(tic=tic, tmag='' if not np.isfinite(tmag) else round(tmag, 2))
    if not tic:
        res['label'], res['note'] = 'TESS-silent', 'no TIC match'
        return res
    m, others = toi_lookup(tois, tic, P)
    res['toi_match'] = m; res['other_tois'] = '; '.join(others)
    got = None
    try:
        got = tess_curves(tic, cache)
    except Exception as e:  # noqa: BLE001
        res['note_fetch'] = f'fetch error {e}'
    if got is not None:
        t, f, src, nsec = got
        t, f = flatten(t, f, dur_d)
        if src != 'SPOC' and src != 'TESS-SPOC':
            depth = depth / (1 + max(_finite(contra), 0)); res['depth_exp'] = depth
        k = clip(f, depth); t, f = t[k], f[k]
        res.update(have_tess=1, tess_source=src, sectors=nsec)
        t0 = mjd_to_btjd(float(c['epoch_mjd']))
        n_cyc = (np.median(t) - t0) / P
        sp = period_sigma(P, dur_d * 24, ntr_k, float(c.get('span_d') or KEPLER_SPAN_D))  # K2: one ~80-d campaign
        drift = abs(n_cyc) * sp
        res['phase_known'] = int(drift < 0.5 * dur_d)
        tc = t0 + round(n_cyc) * P
        snr, _ = expected_snr(t, f, P, dur_d, depth)
        d, e, n, ntr = box_depth(t, f, P, tc, dur_d)
        # transits covered when the phase is unknown: the FEWEST transits with in-transit data over the phases scanned
        # (distinct cycles spanned ignored sector and orbit gaps, so a long-period signal whose transits fell in gaps
        # could be called TESS-contradicts; DeepSeek audit 2026-12-17)
        if res['phase_known']:
            res['ntr_cov'] = int(ntr)
        else:
            dt_cov = min(max(3 * drift, dur_d), P / 2)
            cov = []
            for tt in np.linspace(tc - dt_cov, tc + dt_cov, 41):
                ph_ = ((t - tt) / P + 0.5) % 1.0 - 0.5
                inn_ = np.abs(ph_ * P) < dur_d / 2
                cov.append(len(np.unique(np.round((t[inn_] - tt) / P))))
            res['ntr_cov'] = int(min(cov)) if cov else 0
        res['snr_exp'] = round(float(snr), 2)
        if np.isfinite(d) and e > 0:
            res['sig_pred'], res['depth_pred'] = round(d / e, 2), d
        dt_win = min(max(3 * drift, dur_d), P / 2)
        dp_win = 0.0 if res['phase_known'] else 3 * sp
        b = scan(t, f, P, tc, dur_d, dt_win, dp_win)
        if np.isfinite(b[0]):
            res['sig_best'], res['depth_best'] = round(b[0], 2), b[1]
    res['label'], res['note'] = label(res)
    return res


COLS = ['kic', 'period_d', 'depth_ppm', 'label', 'note', 'tic', 'tmag', 'toi_match', 'other_tois', 'tess_source', 'sectors',
        'ntr_cov', 'snr_exp', 'depth_exp', 'sig_pred', 'depth_pred', 'sig_best', 'depth_best', 'phase_known']


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--in', dest='inp', required=True); ap.add_argument('--out', required=True)
    ap.add_argument('--shard', default='0/1'); ap.add_argument('--cache', default='tess_cache')
    ap.add_argument('--tois', default='tois.csv')
    a = ap.parse_args()
    i, n = map(int, a.shard.split('/'))
    rows = [r for k, r in enumerate(csv.DictReader(open(a.inp, newline=''))) if k % n == i]
    tois = load_tois(a.tois)
    os.makedirs(a.cache, exist_ok=True)
    with open(a.out, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=COLS, extrasaction='ignore'); w.writeheader()
        for c in rows:
            t1 = time.time()
            try:
                r = check(c, tois, a.cache)
            except Exception as e:  # noqa: BLE001
                r = dict(kic=c['kic'], period_d=c['period_d'], depth_ppm=c['depth_ppm'], label='TESS-unclear', note=f'error {e}')
            for k in ('depth_exp', 'depth_pred', 'depth_best'):
                if isinstance(r.get(k), float) and np.isfinite(r[k]):
                    r[k] = round(r[k] * 1e6, 1)
            w.writerow(r); fh.flush()
            print(f"{c['kic']} P={float(c['period_d']):.4f} -> {r['label']}: {r.get('note','')} ({time.time()-t1:.0f} s)", flush=True)


if __name__ == '__main__':
    main()
