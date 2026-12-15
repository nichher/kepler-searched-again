#!/usr/bin/env python3
"""Glow search over a large star list on one machine: download each star's long-cadence light curves from the
public MAST S3 mirror (no credentials), run glow_search.analyse, append the rows, delete the files.

Built for the one-VM full run (scripts/vultr_glow_vm.sh, docs/glow_full_run.md):
  - stars are taken from lines START .. START+COUNT-1 (1-based) of --list, deduplicated, in file order;
  - --workers processes, each star fetched with --fetch-threads parallel GETs (latency, not bandwidth, is the
    limit from a VM), analysed, its files deleted at once, so the disk holds only the stars in flight;
  - results stream to OUT/candidates.csv (glow_search.FIELDS) and OUT/status.txt, one line per star:
        kic status n_files crowdsap cdpp6_ppm teff logg kepmag wall_s
    status = ok | no-data | no-files | error:...; a re-run with the same OUT skips stars already in status.txt;
  - --deadline (epoch seconds): no new star is started after it, the stars in flight finish (each < ~1 min).
Light-curve integrity as in vet_events.fetch: the S3 listing must be complete (IsTruncated false) and every
file must open as FITS with the light-curve columns.
Usage: glow_batch.py --list data/lists/glow_all.txt --start 1 --count 1000 --out OUT --tmp /dev/shm/glow
                     [--known data/known/dr25_koi_ephem.csv] [--workers N] [--fetch-threads 6] [--deadline EPOCH]
"""
import argparse, csv, json, os, re, shutil, sys, time
import urllib.error, urllib.request
from concurrent.futures import ThreadPoolExecutor, ProcessPoolExecutor, FIRST_COMPLETED, wait

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import glow_search as gs  # noqa: E402

S3 = 'https://stpubdata.s3.amazonaws.com'
STATUS_COLS = ['kic', 'status', 'n_files', 'crowdsap', 'cdpp6_ppm', 'teff', 'logg', 'kepmag', 'wall_s']


def _get(url, tries=6):
    """GET with bounded exponential backoff on transient errors (as vet_events._get)."""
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


def fetch_star(kic, d, threads=6):
    """All long-cadence FITS of one star into directory d (created). Returns paths; [] when S3 lists none."""
    from astropy.io import fits
    kp = f'{kic:09d}'
    pre = f'kepler/public/lightcurves/{kp[:4]}/{kp}/'
    xml = _get(f'{S3}/?list-type=2&prefix={pre}').decode()
    if '<IsTruncated>false</IsTruncated>' not in xml:
        raise IOError('S3 listing truncated or malformed')
    keys = sorted(set(re.findall(rf'<Key>({re.escape(pre)}kplr{kp}-\d+_llc\.fits)</Key>', xml)))
    if not keys:
        return []
    os.makedirs(d, exist_ok=True)

    def one(k):
        p = os.path.join(d, os.path.basename(k))
        with open(p, 'wb') as f:
            f.write(_get(f'{S3}/{k}'))
        with fits.open(p) as h:
            if not {'TIME', 'PDCSAP_FLUX', 'SAP_FLUX', 'SAP_QUALITY'} <= set(h[1].columns.names):
                raise IOError(f'{os.path.basename(k)}: missing light-curve columns')
        return p
    with ThreadPoolExecutor(max(1, threads)) as ex:
        return list(ex.map(one, keys))


def header_facts(files):
    """Median CROWDSAP and CDPP6_0 over quarters (extension 1 headers): inputs of the 'quiet star' flag."""
    import numpy as np
    from astropy.io import fits
    cr, cd = [], []
    for fn in files:
        try:
            h = fits.getheader(fn, 1)
        except Exception:  # noqa: BLE001
            continue
        for k, arr in (('CROWDSAP', cr), ('CDPP6_0', cd)):
            v = h.get(k)
            if isinstance(v, (int, float)) and np.isfinite(v):
                arr.append(float(v))
    med = lambda a: float(np.median(a)) if a else float('nan')  # noqa: E731
    return med(cr), med(cd)


def run_star(args):
    kic, tmp, known, opts, threads = args
    t0 = time.time()
    d = os.path.join(tmp, f'{kic:09d}')
    info = dict(kic=kic, n_files=0, crowdsap=float('nan'), cdpp6_ppm=float('nan'),
                teff=float('nan'), logg=float('nan'), kepmag=float('nan'))
    try:
        files = fetch_star(kic, d, threads)
        info['n_files'] = len(files)
        if not files:
            return info, [], 'no-files', time.time() - t0
        info['crowdsap'], info['cdpp6_ppm'] = header_facts(files)
        lc = gs.load_lc(files)
        if lc is None:
            return info, [], 'no-data', time.time() - t0
        for k, kk in (('TEFF', 'teff'), ('LOGG', 'logg'), ('KEPMAG', 'kepmag')):
            info[kk] = lc['hdr'].get(k, float('nan'))
        eph = [(P, ep, dur) for P, ep, dur, _ in known]
        names = [nm for *_, nm in known]
        rows = gs.analyse(kic, lc, eph, float('nan'), eph_names=names, **opts)
        return info, rows, 'ok', time.time() - t0
    except Exception as e:  # noqa: BLE001 - one bad star must not stop a batch
        return info, [], ('error:' + f'{type(e).__name__}:{e}'.replace(' ', '_'))[:160], time.time() - t0
    finally:
        shutil.rmtree(d, ignore_errors=True)


def read_ids(path, start, count):
    ids, seen = [], set()
    with open(path) as fh:
        for i, line in enumerate(fh, 1):
            if i < start:
                continue
            if count and i >= start + count:
                break
            s = line.split()
            if s and s[0].isdigit() and int(s[0]) not in seen:
                seen.add(int(s[0])); ids.append(int(s[0]))
    return ids


def fmt_status(info, st, wall):
    def f(v, p=6):
        return '' if isinstance(v, float) and v != v else (f'{v:.{p}g}' if isinstance(v, float) else str(v))
    return ' '.join([str(info['kic']), st, str(info['n_files']), f(info['crowdsap'], 5), f(info['cdpp6_ppm'], 5),
                     f(info['teff'], 5), f(info['logg'], 4), f(info['kepmag'], 5), f'{wall:.1f}'])


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--list', required=True); ap.add_argument('--start', type=int, default=1)
    ap.add_argument('--count', type=int, default=0, help='lines from --start (0: to the end)')
    ap.add_argument('--out', required=True); ap.add_argument('--tmp', required=True)
    ap.add_argument('--known', help='CSV of known transits to mask (data/known/dr25_koi_ephem.csv)')
    ap.add_argument('--workers', type=int, default=os.cpu_count() or 1)
    ap.add_argument('--fetch-threads', type=int, default=6); ap.add_argument('--deadline', type=float, default=0)
    ap.add_argument('--pmin', type=float, default=0.5); ap.add_argument('--pmax', type=float, default=10.0)
    ap.add_argument('--top', type=int, default=3); ap.add_argument('--trend-scale', type=float, default=15.0)
    a = ap.parse_args(argv)
    if a.start < 1 or a.count < 0 or a.workers < 1:
        ap.error('need start >= 1, count >= 0, workers >= 1')
    os.makedirs(a.out, exist_ok=True); os.makedirs(a.tmp, exist_ok=True)
    ids = read_ids(a.list, a.start, a.count)
    stp, cdp = os.path.join(a.out, 'status.txt'), os.path.join(a.out, 'candidates.csv')
    done = set()
    if os.path.exists(stp):
        # a star counts as done unless its last line is an error (errors are tried again on a re-run)
        last = {}
        for l in open(stp):
            p = l.split()
            if len(p) >= 2 and p[0].isdigit():
                last[int(p[0])] = p[1]
        done = {k for k, st in last.items() if not st.startswith('error')}
    todo = [k for k in ids if k not in done]
    known = gs.read_known(a.known)
    opts = dict(pmin=a.pmin, pmax=a.pmax, top=a.top, trend_scale=a.trend_scale)
    new_csv = not os.path.exists(cdp) or os.path.getsize(cdp) == 0
    t_start = time.time(); n_done = n_rows = 0; counts = {}
    print(f'{len(ids)} stars in lines {a.start}..{a.start + a.count - 1 if a.count else "end"}, {len(done)} already '
          f'done, {len(todo)} to run, {a.workers} workers', flush=True)
    with open(cdp, 'a', newline='') as fc, open(stp, 'a') as fs, ProcessPoolExecutor(a.workers) as ex:
        w = csv.DictWriter(fc, fieldnames=gs.FIELDS, extrasaction='ignore')
        if new_csv:
            w.writeheader()
        it = iter(todo); inflight = set(); stopped = False

        def submit():
            nonlocal stopped
            while not stopped and len(inflight) < 2 * a.workers:
                if a.deadline and time.time() > a.deadline:
                    stopped = True; break
                k = next(it, None)
                if k is None:
                    break
                inflight.add(ex.submit(run_star, (k, a.tmp, known.get(k, []), opts, a.fetch_threads)))
        submit()
        last = time.time()
        while inflight:
            fin, _ = wait(inflight, timeout=60, return_when=FIRST_COMPLETED)
            for fut in fin:
                inflight.discard(fut)
                info, rows, st, wall = fut.result()
                for r in rows:
                    w.writerow(gs.fmt(r))
                fs.write(fmt_status(info, st, wall) + '\n')
                n_done += 1; n_rows += len(rows); key = st.split(':')[0]; counts[key] = counts.get(key, 0) + 1
            fc.flush(); fs.flush()
            if n_done >= 50 and counts.get('error', 0) == n_done:   # broken set-up, not bad stars: stop now
                print(f'all of the first {n_done} stars failed ({st}): stopping', flush=True)
                for fut in inflight:
                    fut.cancel()
                ex.shutdown(wait=True, cancel_futures=True)
                return 3
            if time.time() - last > 60:
                el = time.time() - t_start
                print(f'{time.strftime("%H:%M:%S")} {n_done}/{len(todo)} stars, {n_done / max(el, 1) * 3600:.0f}/h, '
                      f'{counts}', flush=True)
                last = time.time()
            submit()
    el = time.time() - t_start
    left = len(todo) - n_done
    summ = dict(lines_start=a.start, lines_count=a.count, stars_in_range=len(ids), already_done=len(done),
                run=n_done, rows=n_rows, status=counts, not_started=left, wall_s=round(el, 1),
                stars_per_hour=round(n_done / max(el, 1) * 3600), workers=a.workers, stopped_by_deadline=stopped)
    with open(os.path.join(a.out, 'batch_summary.json'), 'w') as fh:
        json.dump(summ, fh, indent=1)
    print(json.dumps(summ), flush=True)
    return 0


if __name__ == '__main__':
    sys.exit(main())
