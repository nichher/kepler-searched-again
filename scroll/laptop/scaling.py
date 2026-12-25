#!/usr/bin/env python3
"""1, 2, 4, 8, 12 threads, every build (old, new, fast): speed-up, efficiency and what limits it.

    python3 scaling.py --work ~/ng_bench --temp-cmd 'CMD PRINTING DEG C'

Run bench.py first (it fetches the data). A thread count that reaches --max-temp
is reported as too hot for all builds and not timed.

How the reason is found, per thread count T:
  waiting   1 - CPU / (T x wall): threads without work, at a barrier or a lock, or
            pushed aside by other programs. More than 10% with one thread means the
            machine was not free, and the table is marked as not valid
  busy      mean number of threads at work in the slice phase; when it stays below
            T the memory budget capped the team, or the last slices were uneven
  dearer    CPU(T) / CPU(1): the same work costs more. Compared with two controls run
            with T processes: pure arithmetic in cache (shared cores, lower clock)
            and a large memory copy (memory speed)
  switches  voluntary context switches per second: high only when a lock is fought over
"""
import argparse, json, multiprocessing as mp, statistics, sys, time
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import bench


def compute(_, seconds=1.5):
    n, end = 0, time.perf_counter() + seconds
    start = time.process_time()
    x = 1
    while time.perf_counter() < end:
        for _ in range(20000):
            x = (x * 1103515245 + 12345) & 0x7fffffff
        n += 1
    return n / max(1e-9, time.process_time() - start)


def copy(_, seconds=1.5):
    a, b = bytearray(64 << 20), bytearray(64 << 20)
    b[:] = a
    n, start = 0, time.perf_counter()
    while time.perf_counter() - start < seconds:
        memoryview(b)[:] = a
        n += 1
    return n * len(a) / (time.perf_counter() - start)


def control(function, threads):
    with mp.Pool(threads) as pool:
        return statistics.mean(pool.map(function, range(threads), chunksize=1))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--work', type=Path, default=Path.home() / 'ng_bench')
    ap.add_argument('--old', type=Path); ap.add_argument('--new', type=Path)
    ap.add_argument('--fast', type=Path); ap.add_argument('--versions', default='old,new,fast')
    ap.add_argument('--volume', type=Path)
    ap.add_argument('--counts', default='1,2,4,8,12'); ap.add_argument('--reps', type=int, default=2)
    ap.add_argument('--budget', type=int, default=2000)
    ap.add_argument('--layers', default='xy:50,xz:21', help='direction:chunk layer')
    ap.add_argument('--temp-cmd'); ap.add_argument('--start-temp', type=float, default=60)
    ap.add_argument('--max-temp', type=float, default=90)
    args = ap.parse_args()
    args.keep = False
    args.work = args.work.expanduser().resolve()
    volume = args.volume or args.work / '0211.zarr'
    meta = json.loads((volume / '0/.zarray').read_text())
    tools = bench.find_tools(args)
    versions = list(tools)
    counts = [int(x) for x in args.counts.split(',')]
    if bench.temperature(args.temp_cmd) is None:
        print('WARNING: no temperature reading: --max-temp is NOT enforced by this script')
    arithmetic = {t: control(compute, t) for t in counts}
    memory = {t: control(copy, t) for t in counts}
    text = [f'Budget {args.budget} MiB, median of {args.reps}.\n\nControls: '
            + '; '.join(f'{t} threads: arithmetic costs {arithmetic[counts[0]] / arithmetic[t]:.2f}x, '
                        f'copy {t * memory[t] / 1e9:.1f} GB/s in all' for t in counts)]
    raw = []
    for item in args.layers.split(','):
        name, index = item.split(':')
        axis = 'xy xz yz'.split().index(name)
        extra = ['--direction', name, '--num-parts', str(-(-meta['shape'][axis] // meta['chunks'][axis])), '--part-id', index]
        files = [p for p in (volume / '0').glob('*/*/*') if p.is_file() and p.relative_to(volume / '0').parts[axis] == index]
        runs = {}
        for rep in range(args.reps):
            order = [(t, v) for t in counts for v in versions]
            for t, v in (reversed(order) if rep % 2 else order):
                if runs.get((t, v)) == 'hot':
                    continue
                args.threads = t
                bench.warm(files)
                try:
                    r = bench.run(tools[v], volume, args.work / f'out_{v}', extra, args.budget, args)
                except bench.TooHot as error:
                    print(f'{name} {t} threads {v}: {error}, too hot, this count is dropped')
                    runs.update({(t, w): 'hot' for w in versions})
                    continue
                runs.setdefault((t, v), []).append(r)
                print(f'{name} {t} threads {v}: {r["wall"]:.1f} s', flush=True)
        hashes = {json.dumps(r['hashes'], sort_keys=True) for rs in runs.values() if rs != 'hot' for r in rs}
        text.append(f'\n## {name} layer {index} (grids of all runs {"SAME" if len(hashes) == 1 else "DIFFERENT"})\n')
        first = runs[(counts[0], 'new')]
        if first != 'hot' and any(1 - r['cpu'] / (counts[0] * r['wall']) > 0.1 for r in first):
            text.append('**NOT VALID: other programs took CPU time during these runs.**\n')
        head = ['Tool', 'Threads', 'Wall s', 'Speed-up', 'Efficiency', 'Read speed-up', 'Slice speed-up', 'Waiting', 'Busy in slice phase', 'Work dearer', 'Switches/s', 'Max C', 'Limit']
        text += ['| ' + ' | '.join(head) + ' |', '|' + '---|' * len(head)]
        for v in versions:
            base, best = None, None
            for t in counts:
                rs = runs[(t, v)]
                if rs == 'hot':
                    text.append(f'| {v} | {t} | too hot |' + ' |' * (len(head) - 3))
                    continue
                med = lambda f: statistics.median(f(r) for r in rs)
                slices = lambda r: sum(s for k, s in r['seconds'].items() if k != 'read_chunk')
                m = dict(wall=med(lambda r: r['wall']), cpu=med(lambda r: r['cpu']), read=med(lambda r: r['read_wall']),
                         phase=med(lambda r: r['wall'] - r['read_wall']), busy=med(lambda r: slices(r) / (r['wall'] - r['read_wall'])),
                         switches=med(lambda r: r['switches'] / r['wall']))
                base = base or dict(m, t=t)
                gain = base['wall'] / m['wall'] * base['t']
                waiting = max(0, 1 - m['cpu'] / (t * m['wall']))
                dearer = m['cpu'] / base['cpu']
                shared = arithmetic[base['t']] / arithmetic[t]
                reasons = []
                if gain / t < 0.8:
                    if m['switches'] > 2000 * t: reasons.append('lock')
                    if m['busy'] < 0.75 * t: reasons.append('slice team too small or uneven')
                    elif waiting > 0.2: reasons.append('waiting at the end of a phase')
                    if dearer > 1.1 * shared: reasons.append('memory speed')
                    if shared > 1.15: reasons.append('shared cores / lower clock')
                pays = best is None or m['wall'] < 0.9 * best
                best = min(best or m['wall'], m['wall'])
                if not pays: reasons.insert(0, '**stopped paying**')
                hot = max((r['hottest'] or 0) for r in rs)
                text.append(f'| {v} | {t} | {m["wall"]:.1f} | {gain:.2f}x | {100 * gain / t:.0f}% | {base["read"] / m["read"] * base["t"]:.2f}x | '
                            f'{base["phase"] / m["phase"] * base["t"]:.2f}x | {100 * waiting:.0f}% | {m["busy"]:.1f} of {t} | {dearer:.2f}x | '
                            f'{m["switches"]:.0f} | {f"{hot:.0f}" if hot else "?"} | {", ".join(reasons) or "-"} |')
                raw.append(dict(m, layer=item, version=v, threads=t, speedup=gain, waiting=waiting, dearer=dearer))
    if 'fast' in versions:
        wall = {(r['layer'], r['version'], r['threads']): r['wall'] for r in raw}
        text.append('\nGain of fast over new: ' + '; '.join(
            f'{layer} ' + ', '.join(f'{t} threads {wall[layer, "new", t] / wall[layer, "fast", t]:.2f}x'
                                    for t in counts if (layer, 'fast', t) in wall and (layer, 'new', t) in wall)
            for layer in args.layers.split(',')))
    (args.work / 'scaling.md').write_text('\n'.join(text) + '\n')
    (args.work / 'scaling.json').write_text(json.dumps(raw, indent=1))
    print('\n' + '\n'.join(text))


if __name__ == '__main__':
    main()
