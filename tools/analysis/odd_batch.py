#!/usr/bin/env python3
"""Lopsided-dip (comet) search over a large star list, for free GitHub-hosted runners.

For each star: download its Kepler long-cadence light curves from the public MAST S3 mirror (fetch code as in
glow_batch.py), run odd_pilot.run_comet on the real light curve AND on the flipped one (f -> 2 - f, the
false-alarm control), keep the top events of each, delete the files.

Outputs in OUT:
  events.csv  kic,flip,rank,t_bkjd,ses,mirror_ses,asym,tau_d   (top --top events per star and per flip)
  status.txt  kic status n_files wall_s                           (a re-run skips stars already ok)
Stars are lines START .. START+COUNT-1 of --list; --skip FILE lists stars already done in an earlier wave.
"""
import argparse, os, re, shutil, sys, time
import urllib.error, urllib.request
from concurrent.futures import ThreadPoolExecutor, ProcessPoolExecutor, FIRST_COMPLETED, wait

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import odd_pilot as op  # noqa: E402

S3 = 'https://stpubdata.s3.amazonaws.com'


def _get(url, tries=6):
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
            if not {'TIME', 'PDCSAP_FLUX', 'SAP_QUALITY'} <= set(h[1].columns.names):
                raise IOError(f'{os.path.basename(k)}: missing light-curve columns')
        return p
    with ThreadPoolExecutor(max(1, threads)) as ex:
        return list(ex.map(one, keys))


def run_star(args):
    kic, tmp, top, threads = args
    t0 = time.time()
    d = os.path.join(tmp, f'{kic:09d}')
    rows, nf = [], 0
    try:
        files = fetch_star(kic, d, threads)
        nf = len(files)
        if not files:
            return kic, rows, 'no-files', nf, time.time() - t0
        for flip in (0, 1):
            out = op.run_comet((kic, tmp, bool(flip), []))
            if 'error' in out:
                return kic, [], ('error:' + out['error'].replace(' ', '_'))[:160], nf, time.time() - t0
            for rank, e in enumerate(out['events'][:top], 1):
                rows.append((kic, flip, rank, e['t'], e['ses'], e['mirror_ses'], e['asym'], e['tau_d']))
        return kic, rows, 'ok', nf, time.time() - t0
    except Exception as e:  # noqa: BLE001 - one bad star must not stop a batch
        return kic, [], ('error:' + f'{type(e).__name__}:{e}'.replace(' ', '_'))[:160], nf, time.time() - t0
    finally:
        shutil.rmtree(d, ignore_errors=True)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--list', required=True); ap.add_argument('--start', type=int, default=1)
    ap.add_argument('--count', type=int, default=0); ap.add_argument('--skip')
    ap.add_argument('--out', required=True); ap.add_argument('--tmp', required=True)
    ap.add_argument('--workers', type=int, default=os.cpu_count() or 1)
    ap.add_argument('--fetch-threads', type=int, default=6); ap.add_argument('--deadline', type=float, default=0)
    ap.add_argument('--top', type=int, default=5)
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True); os.makedirs(a.tmp, exist_ok=True)
    ids, seen = [], set()
    with open(a.list) as fh:
        for i, line in enumerate(fh, 1):
            if i < a.start or (a.count and i >= a.start + a.count):
                continue
            s = line.split()
            if s and s[0].isdigit() and int(s[0]) not in seen:
                seen.add(int(s[0])); ids.append(int(s[0]))
    skip = set()
    if a.skip and os.path.exists(a.skip):
        skip = {int(x) for x in open(a.skip).read().split() if x.isdigit()}
    stp, evp = os.path.join(a.out, 'status.txt'), os.path.join(a.out, 'events.csv')
    if os.path.exists(stp):
        for l in open(stp):
            p = l.split()
            if len(p) >= 2 and p[0].isdigit() and not p[1].startswith('error'):
                skip.add(int(p[0]))
    todo = [k for k in ids if k not in skip]
    print(f'{len(ids)} stars in range, {len(ids) - len(todo)} skipped, {len(todo)} to run, {a.workers} workers',
          flush=True)
    new = not os.path.exists(evp)
    t_start, n, errs = time.time(), 0, 0
    with open(evp, 'a') as fe, open(stp, 'a') as fs, ProcessPoolExecutor(a.workers) as ex:
        if new:
            fe.write('kic,flip,rank,t_bkjd,ses,mirror_ses,asym,tau_d\n')
        it = iter(todo); inflight = set(); stopped = False

        def submit():
            nonlocal stopped
            while not stopped and len(inflight) < 2 * a.workers:
                if a.deadline and time.time() > a.deadline:
                    stopped = True; break
                k = next(it, None)
                if k is None:
                    break
                inflight.add(ex.submit(run_star, (k, a.tmp, a.top, a.fetch_threads)))
        submit(); last = time.time()
        while inflight:
            fin, _ = wait(inflight, timeout=60, return_when=FIRST_COMPLETED)
            for fut in fin:
                inflight.discard(fut)
                kic, rows, st, nf, wall = fut.result()
                for r in rows:
                    fe.write(','.join(str(x) for x in r) + '\n')
                fs.write(f'{kic} {st} {nf} {wall:.1f}\n')
                n += 1; errs += st.startswith('error')
            fe.flush(); fs.flush()
            if n >= 50 and errs == n:
                print('all of the first 50 stars failed: stopping', flush=True)
                for fut in inflight:
                    fut.cancel()
                return 3
            if time.time() - last > 120:
                el = time.time() - t_start
                print(f'{n} done, {errs} errors, {3600 * n / el:.0f} stars/h', flush=True); last = time.time()
            submit()
    el = time.time() - t_start
    print(f'finished: {n} stars, {errs} errors, {el / 60:.1f} min, {3600 * n / max(el, 1):.0f} stars/h', flush=True)
    return 0


if __name__ == '__main__':
    sys.exit(main())
