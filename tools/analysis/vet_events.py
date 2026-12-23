#!/usr/bin/env python3
"""Look at the light curve around single events: plot + shape metrics, to sort real transit-like dips
from the usual Kepler single-event impostors.

Impostors and what separates them:
  - sudden pixel sensitivity dropout (SPSD): a step down that does not recover -> large 'step'
  - stellar variability / spot: no flat baseline, the dip is part of a wave -> large 'wiggle'
  - systematic at a gap edge or momentum dump -> 'gap_near', 'qual' flags
  - eclipsing-binary eclipse: V-shaped and/or deep (shape needs a look; depth > ~3% is suspicious)
A transit: flat baseline both sides at the same level, a dip of duration ~ the matched template, and
the same dip in SAP flux (so not made by PDC's corrections).

Input: CSV with columns kic, time_mjd, dur_h (single_events.py output; double candidates are passed with
--double: t1_mjd/t2_mjd). Downloads long-cadence FITS from STScI's AWS mirror into --cache.
Output: --outdir/<kic>.png and --outdir/metrics.csv, with pass=1 for events that look transit-like by the
numbers (SNR >= 7 in PDC with red noise included, no step > 4 sigma, variability < 1.5x the depth, same depth in SAP within 2x, >= 3 unflagged in-event
cadences covering >= 60% of the event and < 50% flagged, no step > 4 sigma, out-of-event variability < 1.5x the depth, no data gap within the event).
Pass is a pre-filter for looking, not a verdict.
Usage: vet_events.py candidates.csv --top 40 --outdir vet --cache lc_cache
"""
import argparse, csv, fcntl, glob, json, math, os, re, sys, urllib.request
import numpy as np
from astropy.io import fits
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

S3 = 'https://stpubdata.s3.amazonaws.com'
BKJD_TO_MJD = 2454833.0 - 2400000.5


def _get(url, tries=6):
    """GET with bounded exponential backoff on transient errors (connection refused/reset, timeouts, 5xx)."""
    import time, urllib.error
    for i in range(tries):
        try:
            return urllib.request.urlopen(url, timeout=60).read()
        except urllib.error.HTTPError as e:
            if e.code < 500 or i == tries - 1:
                raise
        except (urllib.error.URLError, TimeoutError, ConnectionError, OSError):
            if i == tries - 1:
                raise
        time.sleep(min(60, 2 ** i) + 0.1 * i)


def list_files(kic):
    """names of a star's long-cadence light-curve files in the archive (listing only, no download)"""
    kp = f'{kic:09d}'; pre = f'kepler/public/lightcurves/{kp[:4]}/{kp}/'
    xml = _get(f'{S3}/?list-type=2&prefix={pre}', tries=3).decode()
    if '<IsTruncated>false</IsTruncated>' not in xml:
        raise IOError(f'S3 listing for {kic} truncated or malformed')
    return sorted(set(re.findall(rf'<Key>{re.escape(pre)}(kplr{kp}-\d+_llc\.fits)</Key>', xml)))


def fetch(kic, cache):
    """All long-cadence FITS of a star. The cache is trusted only when a manifest written after a complete,
    untruncated S3 listing and full download says so; downloads go to a per-process temp name and are
    checked (opens as FITS, has the light-curve columns) before the atomic rename. One process per star
    at a time (lock file)."""
    import fcntl
    kp = f'{kic:09d}'
    d = os.path.join(cache, kp)
    os.makedirs(d, exist_ok=True)
    man = os.path.join(d, 'MANIFEST')
    with open(os.path.join(d, '.lock'), 'w') as lk:
        fcntl.flock(lk, fcntl.LOCK_EX)
        if os.path.exists(man):
            names = open(man).read().split()
            paths = [os.path.join(d, n) for n in names]
            if names and all(os.path.exists(x) for x in paths):
                return paths
        pre = f'kepler/public/lightcurves/{kp[:4]}/{kp}/'
        xml = _get(f'{S3}/?list-type=2&prefix={pre}').decode()
        if '<IsTruncated>false</IsTruncated>' not in xml:
            raise IOError(f'S3 listing for {kic} truncated or malformed')
        keys = sorted(set(re.findall(rf'<Key>({re.escape(pre)}kplr{kp}-\d+_llc\.fits)</Key>', xml)))
        if not keys:
            raise IOError(f'no light curves listed for {kic}')
        out = []
        for k in keys:
            p = os.path.join(d, os.path.basename(k))
            if not os.path.exists(p):
                tmp = f'{p}.{os.getpid()}.part'
                with open(tmp, 'wb') as f:
                    f.write(_get(f'{S3}/{k}'))
                with fits.open(tmp) as h:          # integrity: must parse and carry the columns we use
                    cols = h[1].columns.names
                    if not {'TIME', 'PDCSAP_FLUX', 'SAP_FLUX', 'SAP_QUALITY'} <= set(cols):
                        raise IOError(f'{k}: missing light-curve columns')
                os.replace(tmp, p)
            out.append(p)
        with open(man + '.tmp', 'w') as f:
            f.write('\n'.join(os.path.basename(x) for x in out) + '\n')
        os.replace(man + '.tmp', man)
        return out


def load(files):
    T, P, S, Q, QT = [], [], [], [], []
    for f in files:
        with fits.open(f) as h:
            t = h[1].data
            q = h[0].header.get('QUARTER', -1)
            tt = np.asarray(t['TIME'], float) + BKJD_TO_MJD
            for arr, col in ((P, 'PDCSAP_FLUX'), (S, 'SAP_FLUX')):
                x = np.asarray(t[col], float); m = np.nanmedian(x); arr.append(x / m if m else x)
            T.append(tt); Q.append(np.asarray(t['SAP_QUALITY'], int)); QT.append(np.full(tt.size, q))
    return (np.concatenate(T), np.concatenate(P), np.concatenate(S), np.concatenate(Q), np.concatenate(QT))


CAD = 29.4243814 / 1440   # long cadence, days


def metrics(t, f, q, tc, dur_h):
    """Shape metrics of one event. Baselines are 1 d on each side, kept clear of the event by half a
    duration (or 0.1 d) so a slightly off-centre or long event does not leak into them. The depth error
    includes red noise: the scatter of duration-long bin means away from the event, not only the
    per-cadence scatter / sqrt(n)."""
    d = dur_h / 24
    ok = np.isfinite(t) & np.isfinite(f) & (q == 0)
    t, f = t[ok], f[ok]
    inn = np.abs(t - tc) <= d / 2
    m = max(0.5 * d, 0.1)
    pre = (t >= tc - d / 2 - m - 1.0) & (t < tc - d / 2 - m)
    post = (t > tc + d / 2 + m) & (t <= tc + d / 2 + m + 1.0)
    n_exp = max(1, int(round(d / CAD)))
    valid_frac = round(min(1.0, inn.sum() / n_exp), 2)
    span = np.abs(t - tc) <= 2 * d + 0.5
    cover = span.sum() / max(1, int(round((4 * d + 1.0) / CAD)))
    near = np.sort(t[span])
    gap_near = int(near.size < 2 or np.max(np.diff(near)) > 0.1 or cover < 0.8)
    bad = dict(n_in=int(inn.sum()), n_good_in=int(inn.sum()), valid_frac_in=valid_frac, depth_ppm=np.nan,
               snr=np.nan, step_sig=np.nan, wiggle=np.nan, gap_near=1, one_sided=1)
    # a transit next to a data gap keeps a one-sided baseline (real ones do sit at gap edges)
    two_sided = pre.sum() >= 5 and post.sum() >= 5
    if inn.sum() < 2 or (pre.sum() < 5 and post.sum() < 5):
        return bad
    bl = np.r_[f[pre], f[post]]
    base = np.median(bl)
    white = 1.4826 * np.median(np.abs(bl - base))
    depth = base - np.median(f[inn])
    step = np.median(f[pre]) - np.median(f[post]) if two_sided else 0.0
    # red noise on the event's own timescale: MAD of means of n_in-cadence bins in +-3 d, event excluded
    ctx = (np.abs(t - tc) <= 3) & (np.abs(t - tc) > d / 2 + m)
    nb = max(2, int(inn.sum()))
    fc = f[ctx]
    k = fc.size // nb
    red = 1.4826 * np.median(np.abs(fc[:k * nb].reshape(k, nb).mean(1) - base)) if k >= 5 else np.nan
    err = max(white / math.sqrt(max(inn.sum(), 1)), red if math.isfinite(red) else 0.0)
    # variability around the event, on the event's timescale, relative to the depth
    nk = max(3, int(d / CAD))
    cf = f[(np.abs(t - tc) <= 3)]; ct = t[(np.abs(t - tc) <= 3)]
    if cf.size > nk + 5:
        sm = np.convolve(cf, np.ones(nk) / nk, mode='valid'); tm = ct[nk // 2: nk // 2 + sm.size]
        sm = sm[np.abs(tm - tc) > d / 2 + m] if np.any(np.abs(tm - tc) > d / 2 + m) else sm
    else:
        sm = cf
    wig = (np.percentile(sm, 95) - np.percentile(sm, 5)) / depth if depth > 0 else np.inf
    return dict(n_in=int(inn.sum()), n_good_in=int(inn.sum()), valid_frac_in=valid_frac,
                depth_ppm=round(depth * 1e6, 1),
                snr=round(depth / err, 1) if err > 0 else np.nan,
                # step in units of the same (red-noise-aware) error: a slow trend is not a sudden step
                step_sig=round(step / (err * math.sqrt(2)), 1) if err > 0 else np.nan,
                one_sided=int(not two_sided),
                wiggle=round(wig, 2), gap_near=gap_near)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('csv'); ap.add_argument('--top', type=int, default=40)
    ap.add_argument('--outdir', default='vet'); ap.add_argument('--cache', default='lc_cache')
    ap.add_argument('--double', action='store_true')
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    rows = list(csv.DictReader(open(a.csv)))[:a.top]
    out, failed = [], []
    # Checkpoint: one JSON line per finished candidate, {"key", "n", "rows"}; a killed run resumes from it.
    # The key is the full candidate identity (mode, KIC, every event time and duration), a group is accepted
    # only with all its rows, and the out dir is locked so two vetters never share a checkpoint.
    part = os.path.join(a.outdir, 'metrics.partial.v2.jsonl')
    lockf = open(os.path.join(a.outdir, '.vet.lock'), 'w')
    try:
        fcntl.flock(lockf, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except OSError:
        sys.exit(f'{a.outdir} is in use by another vet_events run')
    done = {}
    if os.path.exists(part):
        for ln in open(part):
            try:
                x = json.loads(ln)
            except ValueError:
                continue  # half-written last line: that candidate is simply redone
            if isinstance(x, dict) and len(x.get('rows', [])) == x.get('n') and sorted(r['event'] for r in x['rows']) == list(range(1, x['n'] + 1)):
                done[x['key']] = x['rows']
    seen = set()
    for r in rows:
        kic = int(r['kic'])
        events = ([(float(r['t1_mjd']), float(r['dur1_h'])), (float(r['t2_mjd']), float(r['dur2_h']))]
                  if a.double else [(float(r['time_mjd']), float(r['dur_h']))])
        key = ('double' if a.double else 'single') + f':{kic}:' + ';'.join(f'{tc:.5f}/{d:g}' for tc, d in events)
        if key in seen:
            continue  # duplicate input row
        seen.add(key)
        if key in done:
            out.extend(done[key]); continue
        n0 = len(out)
        try:
            t, pdc, sap, q, qt = load(fetch(kic, a.cache))
        except Exception as e:
            print(f'{kic}: download/read failed: {e}', file=sys.stderr); failed.append((kic, str(e))); continue
        fig, axs = plt.subplots(len(events), 2, figsize=(12, 3.2 * len(events)), squeeze=False)
        for j, (tc, dur) in enumerate(events):
            m = metrics(t, pdc, q, tc, dur); ms = metrics(t, sap, q, tc, dur)
            win = np.abs(t - tc) <= dur / 48
            out.append(dict(kic=kic, event=j + 1, time_mjd=tc, dur_h=dur, quarter=int(qt[np.nanargmin(np.abs(t - tc))]),
                            flagged_frac_in=round(float(np.mean(q[win] != 0)), 2) if win.any() else 1.0,
                            **m, sap_depth_ppm=ms['depth_ppm'], qual_flags_near=int(np.any(q[np.abs(t - tc) <= dur / 24] != 0))))
            for k, (w, ax) in enumerate(zip((3.0, 0.5 + 1.5 * dur / 24), axs[j])):
                s = np.abs(t - tc) <= w
                ax.plot(t[s] - tc, sap[s] - np.nanmedian(sap[s]) + np.nanmedian(pdc[s]) - 3 * np.nanstd(pdc[s]), '.', ms=2, color='0.6', label='SAP (offset)')
                bad = s & (q != 0)
                ax.plot(t[s] - tc, pdc[s], '.', ms=3, color='C0', label='PDCSAP')
                ax.plot(t[bad] - tc, pdc[bad], 'x', ms=4, color='C3', label='quality flag')
                ax.axvspan(-dur / 48, dur / 48, color='C1', alpha=0.15)
                ax.set_xlabel(f'days from MJD {tc:.3f}'); ax.set_ylabel('relative flux')
                if k == 0:
                    ax.set_title(f'KIC {kic} event {j+1}: dur {dur} h, depth {m["depth_ppm"]} ppm, SNR {m["snr"]}, step {m["step_sig"]}σ, wiggle {m["wiggle"]}', fontsize=9)
                    ax.legend(fontsize=7, loc='lower left')
        fig.tight_layout(); fig.savefig(os.path.join(a.outdir, f'{kic}.png'), dpi=90); plt.close(fig)
        with open(part, 'a') as pf:
            pf.write(json.dumps(dict(key=key, n=len(events), rows=out[n0:]), default=float) + '\n')
            pf.flush(); os.fsync(pf.fileno())
        print(f'{kic}: done', file=sys.stderr)
    for r in out:
        f = lambda k: float(r[k]) if r[k] is not None else float('nan')
        d, sd = f('depth_ppm'), f('sap_depth_ppm')
        r['pass'] = int(f('snr') >= 7 and d > 0 and sd > 0 and 0.5 < sd / d < 2 and r['n_good_in'] >= 3
                        and f('flagged_frac_in') < 0.5 and f('valid_frac_in') >= 0.6 and abs(f('step_sig')) < 4 and f('wiggle') < 1.5
                        and not r.get('one_sided') and not r.get('gap_near'))
        # an event with a baseline on one side only, or next to a gap, cannot be step-tested: it goes to review
        r['review'] = int(not r['pass'] and (bool(r.get('one_sided')) or bool(r.get('gap_near'))) and f('snr') >= 7)
    if out:
        with open(os.path.join(a.outdir, 'metrics.csv'), 'w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
    with open(os.path.join(a.outdir, 'failed.csv'), 'w') as fh:
        fh.write('kic,error\n' + ''.join(f'{k},"{e}"\n' for k, e in failed))
    if failed:
        print(f'{len(failed)} of {len(rows)} stars could not be vetted (see failed.csv)', file=sys.stderr)
        return 2
    return 0


if __name__ == '__main__':
    sys.exit(main())
