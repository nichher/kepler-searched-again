#!/usr/bin/env python3
"""Weirdness search, streaming batch: download a star, compute its features, delete it, move on.

Used by .github/workflows/weird-hosted.yml for the full run, where no light-curve cache can be kept.
Writes OUT/features.jsonl (one JSON object per star, the same fields as weird_features.py) and
OUT/status.txt (kic status). A star already in features.jsonl is skipped, so a run can be restarted.

Usage: weird_batch.py --list FILE --start 1 --count N --out DIR --tmp DIR [--workers 4]
                      [--fetch-workers 8] [--fetch-threads 4] [--deadline EPOCH]
"""
import argparse, json, os, sys, time
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, ThreadPoolExecutor, wait

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import weird_features  # noqa: E402
import weird_fetch  # noqa: E402


def fetch(kic, tmp, threads):
    t0 = time.time()
    try:
        st, _ = weird_fetch.fetch_cache(kic, tmp, threads)
    except Exception as e:  # noqa: BLE001 - one bad star must not stop a batch
        st = ('error:' + f'{type(e).__name__}:{e}'.replace(' ', '_'))[:160]
    return kic, st, time.time() - t0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--list', required=True); ap.add_argument('--start', type=int, default=1)
    ap.add_argument('--count', type=int); ap.add_argument('--out', required=True); ap.add_argument('--tmp', required=True)
    ap.add_argument('--workers', type=int, default=4); ap.add_argument('--fetch-workers', type=int, default=8)
    ap.add_argument('--fetch-threads', type=int, default=4); ap.add_argument('--deadline', type=float, default=0)
    a = ap.parse_args()
    lines = [l.split()[0] for l in open(a.list) if l.strip() and not l.startswith('#')]
    kics = [int(x) for x in lines[a.start - 1:(a.start - 1 + a.count) if a.count else None]]
    os.makedirs(a.out, exist_ok=True); os.makedirs(a.tmp, exist_ok=True)
    fj = os.path.join(a.out, 'features.jsonl')
    done = set()
    if os.path.exists(fj):
        for l in open(fj):
            try:
                done.add(int(json.loads(l)['kic']))
            except (ValueError, KeyError):
                pass
    todo = [k for k in kics if k not in done]
    print(f'{len(kics)} stars, {len(done)} already done, {len(todo)} to do', flush=True)
    feats_out = open(fj, 'a'); stat_out = open(os.path.join(a.out, 'status.txt'), 'a')
    fpool = ThreadPoolExecutor(a.fetch_workers); ppool = ProcessPoolExecutor(a.workers)
    fpend, ppend = {}, {}
    nxt, n_ok, n_bad, t0 = 0, 0, 0, time.time()
    stopped = False
    while True:
        while (not stopped and nxt < len(todo) and len(fpend) < 2 * a.fetch_workers
               and len(ppend) < 3 * a.workers):
            if a.deadline and time.time() > a.deadline:
                stopped = True
                print(f'deadline reached with {len(todo) - nxt} stars not started', flush=True)
                break
            k = todo[nxt]; nxt += 1
            fpend[fpool.submit(fetch, k, a.tmp, a.fetch_threads)] = k
        if not fpend and not ppend:
            break
        fin, _ = wait(list(fpend) + list(ppend), return_when=FIRST_COMPLETED)
        for f in fin:
            if f in fpend:
                k = fpend.pop(f)
                kic, st, dt = f.result()
                if st in ('ok', 'cached'):
                    p = os.path.join(a.tmp, f'{kic}.npz')
                    ppend[ppool.submit(weird_features.safe, p)] = (kic, p)
                else:
                    stat_out.write(f'{kic} {st}\n'); n_bad += 1
            else:
                kic, p = ppend.pop(f)
                try:
                    row = f.result()
                except Exception as e:  # noqa: BLE001 - a worker crash loses one star, not the batch
                    row = {'kic': kic, 'status': f'error:{type(e).__name__}:{e}'[:120]}
                try:
                    os.remove(p)
                except OSError:
                    pass
                feats_out.write(json.dumps(row, default=float) + '\n')
                stat_out.write(f'{kic} {row.get("status")}\n')
                n_ok += row.get('status') == 'ok'; n_bad += row.get('status') != 'ok'
                if (n_ok + n_bad) % 500 == 0:
                    feats_out.flush(); stat_out.flush()
                    el = time.time() - t0
                    print(f'{n_ok + n_bad}/{len(todo)} done, {n_ok} ok, {(n_ok + n_bad) / el:.2f} stars/s', flush=True)
    feats_out.close(); stat_out.close()
    fpool.shutdown(); ppool.shutdown()
    print(f'finished: {n_ok} ok, {n_bad} not ok, {nxt} of {len(todo)} started, {time.time() - t0:.0f} s', flush=True)


if __name__ == '__main__':
    sys.exit(main())
