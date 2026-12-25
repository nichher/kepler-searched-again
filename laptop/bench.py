#!/usr/bin/env python3
"""Compare vc_gen_normalgrids unchanged (old), with the two decode-once commits (new) and
with the faster thinning on top (fast, when build.sh made it) on public PHerc0211 data.

    python3 bench.py --work ~/ng_bench --threads 8 --temp-cmd 'CMD PRINTING DEG C'

Downloads three chunk layers of the published m7 surface prediction (XY z=50,
107 MB; XZ y=21 and YZ x=21, a few hundred MB each), then runs all builds
alternated at 512 MiB, 2000 MiB and the largest budget the old tool can use in
the free memory. Every .grid file of every run is hashed and compared.
Preview images are written as by default; which slices get one depends on thread timing
in every build, so they are not compared.

The third build is kept only if every grid is the same everywhere and it makes the whole
tool at least 1.25 times faster than new; the last line says so.

Heat: a run starts only when the CPU is at or below --start-temp, all builds use
the same --threads, and the highest temperature is noted. When a run passes
--max-temp it is stopped, and the whole case starts again for ALL builds with a
quarter fewer threads: a paused or throttled run is never timed.
Use --whole DIR to run a complete local prediction instead of the three layers.
Only the standard library is needed.
"""
import argparse, concurrent.futures as cf, hashlib, json, os, re, shutil, signal, statistics
import subprocess, sys, threading, time, urllib.parse, urllib.request
from pathlib import Path

BUCKET = 'https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/'
VOLUME = ('PHerc0211/representations/predictions/surfaces/'
          '20250821151803-surface-20260413222639-surface-m7-L0-th0.2.zarr')
LAYERS = [('xy', 0, 50), ('xz', 1, 21), ('yz', 2, 21)]
MIB = 1 << 20


class TooHot(Exception):
    pass


def list_level(work):
    cache = work / 'chunks.json'
    if cache.exists():
        return json.loads(cache.read_text())
    keys, token = {}, None
    while True:
        query = {'list-type': 2, 'max-keys': 1000, 'prefix': VOLUME + '/0/'}
        if token:
            query['continuation-token'] = token
        text = urllib.request.urlopen(BUCKET + '?' + urllib.parse.urlencode(query), timeout=60).read().decode()
        for key, size in re.findall(r'<Key>([^<]+)</Key>.*?<Size>(\d+)</Size>', text, re.S):
            keys[key[len(VOLUME) + 1:]] = int(size)
        found = re.search(r'<NextContinuationToken>([^<]+)<', text)
        if not found:
            break
        token = found.group(1)
    cache.write_text(json.dumps(keys))
    return keys


def fetch(work):
    root = work / '0211.zarr'
    (root / '0').mkdir(parents=True, exist_ok=True)
    keys = list_level(work)
    wanted = {}
    for name, axis, index in LAYERS:
        chosen = {k: s for k, s in keys.items()
                  if re.fullmatch(r'0/\d+/\d+/\d+', k) and int(k.split('/')[1 + axis]) == index}
        print(f'{name} layer {index}: {len(chosen)} chunks, {sum(chosen.values()) / 1e6:.0f} MB')
        wanted.update(chosen)

    def get(item):
        key, size = item
        path = root / key
        if path.exists() and path.stat().st_size == size:
            return
        path.parent.mkdir(parents=True, exist_ok=True)
        for attempt in range(4):
            try:
                data = urllib.request.urlopen(BUCKET + VOLUME + '/' + key, timeout=60).read()
                if len(data) == size:
                    path.with_suffix('.part').write_bytes(data)
                    path.with_suffix('.part').rename(path)
                    return
            except OSError:
                time.sleep(2 ** attempt)
        raise RuntimeError(f'could not download {key}')

    with cf.ThreadPoolExecutor(16) as pool:
        list(pool.map(get, wanted.items()))
    for name in ('.zattrs', '.zgroup', '0/.zarray'):
        (root / name).write_bytes(urllib.request.urlopen(BUCKET + VOLUME + '/' + name, timeout=60).read())
    return root


def temperature(command):
    if not command:
        return None
    try:
        return float(subprocess.run(command, shell=True, capture_output=True, text=True, timeout=20).stdout.split()[0])
    except (ValueError, IndexError, subprocess.TimeoutExpired):
        return None


def available_bytes():
    return int(re.search(r'MemAvailable:\s+(\d+)', Path('/proc/meminfo').read_text()).group(1)) * 1024


def warm(files):
    for path in files:
        with open(path, 'rb') as f:
            while f.read(1 << 22):
                pass


def preview(args):
    every = getattr(args, 'preview_every', None)
    return [] if every is None else ['--preview-every', str(every)]


def run(binary, volume, out, extra, budget, args):
    limit = time.time() + 1200
    while (t := temperature(args.temp_cmd)) is not None and t > args.start_temp and time.time() < limit:
        time.sleep(5)
    if out.exists():
        shutil.rmtree(out)  # an error here must stop: leftover grids would be skipped
    command = [str(binary), 'generate', '-i', str(volume), '-o', str(out), *extra,
               '--prune-min-length-px', '20', *preview(args),
               '--chunk-budget-mib', str(budget), '--metrics-json', str(out) + '.json']
    env = dict(os.environ, OMP_NUM_THREADS=str(args.threads))
    hottest, hot = t or 0.0, False
    start = time.perf_counter()
    with open(str(out) + '.log', 'w') as log:
        process = subprocess.Popen(command, env=env, stdout=log, stderr=subprocess.STDOUT)
        done = threading.Event()

        def watch():
            nonlocal hottest, hot
            while not done.wait(2):
                now = temperature(args.temp_cmd)
                if now is not None:
                    hottest = max(hottest, now)
                    if now >= args.max_temp and not hot:
                        hot = True
                        process.send_signal(signal.SIGKILL)
        watcher = threading.Thread(target=watch, daemon=True)
        watcher.start()
        _, status, usage = os.wait4(process.pid, 0)
        wall = time.perf_counter() - start
        process.returncode = os.waitstatus_to_exitcode(status)
        done.set()
        watcher.join()
    if hot:
        raise TooHot(f'{hottest:.0f} C')
    if process.returncode:
        raise RuntimeError(f'{binary} failed ({process.returncode}), see {out}.log')
    hashes = {}
    for path in sorted(out.rglob('*.grid')):
        hashes[str(path.relative_to(out))] = hashlib.sha256(path.read_bytes()).hexdigest()
    sizes = [p.stat().st_size for p in out.rglob('*.grid')]
    size = sum(sizes)
    if not args.keep:
        shutil.rmtree(out)
    metrics = json.loads(Path(str(out) + '.json').read_text())
    if any(d['skipped_existing'] for d in metrics['directions']):
        raise RuntimeError('the run skipped grids that were already there')
    expected = sum(d['sampled_slices'] for d in metrics['directions'])
    if len(hashes) != expected:
        raise RuntimeError(f'{len(hashes)} grid files for {expected} slices')
    seconds = {}
    reads = 0
    for direction in metrics['directions']:
        for name, value in direction['timings'].items():
            if name == 'thinning_detail':
                continue
            seconds[name] = seconds.get(name, 0) + value['total_seconds']
            if name == 'read_chunk':
                reads += value['count']
    return dict(wall=wall, cpu=usage.ru_utime + usage.ru_stime, peak_gb=usage.ru_maxrss * 1024 / 1e9,
                read_wall=seconds.get('read_chunk', 0), layer_reads=reads, seconds=seconds,
                switches=usage.ru_nvcsw, sys=usage.ru_stime, hottest=hottest or None, files=len(hashes), nonempty=sum(n > 0 for n in sizes), grid_gb=size / 1e9, hashes=hashes)


def find_tools(args):
    tools = {}
    for name in args.versions.split(','):
        given = getattr(args, name)
        found = [given] if given else [p for p in (args.work / f'build-{name}').rglob('vc_gen_normalgrids') if p.is_file()]
        if found:
            tools[name] = found[0].resolve()
        elif name != 'fast':
            sys.exit(f'no {name} vc_gen_normalgrids: run build.sh first')
    return tools


def digest(hashes):
    return hashlib.sha256(json.dumps(hashes, sort_keys=True).encode()).hexdigest()[:16]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--work', type=Path, default=Path.home() / 'ng_bench')
    ap.add_argument('--old', type=Path)
    ap.add_argument('--new', type=Path)
    ap.add_argument('--fast', type=Path)
    ap.add_argument('--versions', default='old,new,fast')
    ap.add_argument('--threads', type=int, default=8)
    ap.add_argument('--reps', type=int, default=3)
    ap.add_argument('--budgets', default='512,2000,best', help='MiB, or "best"')
    ap.add_argument('--layers', default='xy,xz,yz')
    ap.add_argument('--whole', type=Path, help='run all directions of this complete local prediction')
    ap.add_argument('--temp-cmd', help='shell command that prints the CPU temperature in deg C')
    ap.add_argument('--start-temp', type=float, default=60)
    ap.add_argument('--max-temp', type=float, default=90)
    ap.add_argument('--preview-every', type=int, help='default: leave the tool at its own default, 100')
    ap.add_argument('--keep', action='store_true', help='keep the grids of each run')
    args = ap.parse_args()
    args.work = args.work.expanduser().resolve()
    tools = find_tools(args)
    versions = list(tools)
    if temperature(args.temp_cmd) is None:
        print('WARNING: no temperature reading: --max-temp is NOT enforced by this script')
    args.work.mkdir(parents=True, exist_ok=True)
    if args.whole:
        volume = args.whole.resolve()
        cases = [('whole', None, [])]
    else:
        volume = fetch(args.work)
        cases = []
    shape = json.loads((volume / '0/.zarray').read_text())
    size, chunk = shape['shape'], shape['chunks']
    if not args.whole:
        for name, axis, index in LAYERS:
            if name in args.layers.split(','):
                parts = -(-size[axis] // chunk[axis])
                cases.append((f'{name} layer {index}', axis,
                              ['--direction', name, '--num-parts', str(parts), '--part-id', str(index)]))
    rows, everything, verdict = [], [], []
    for label, axis, extra in cases:
        # The old tool holds budget + 2 full slices per thread.
        area = max(size[0] * size[1] * size[2] // size[a] for a in ([axis] if axis is not None else range(3)))
        depth = max(chunk) if axis is None else chunk[axis]
        # Rounded up: one slice less per batch would make the old tool read the layer twice.
        best = min(-(-area * depth // MIB), int(0.6 * available_bytes() - 2 * area * args.threads) // MIB)
        budgets = []
        for text in args.budgets.split(','):
            budget = best if text == 'best' else int(text)
            if budget > 0 and budget not in budgets:
                budgets.append(budget)
        files = [p for p in (volume / '0').rglob('*') if p.is_file() and (
            axis is None or (p.parent.parent.parent.name == '0' and
                             int(p.relative_to(volume / '0').parts[axis]) == extra_index(extra)))]
        warmable = sum(p.stat().st_size for p in files) < 0.5 * available_bytes()
        if not warmable:
            print(f'{label}: the input is too large to read into memory first; use --reps 2 or more')
        while True:
            results = {}
            try:
                for rep in range(args.reps):
                    order = [(b, v) for b in budgets for v in versions]
                    if rep % 2:
                        order.reverse()
                    for budget, version in order:
                        if warmable:
                            warm(files)
                        out = args.work / f'out_{version}'
                        r = run(tools[version], volume, out, extra, budget, args)
                        results.setdefault((budget, version), []).append(r)
                        print(f'{label} {budget} MiB {version} run {rep + 1}: {r["wall"]:.1f} s, '
                              f'peak {r["peak_gb"]:.2f} GB, {r["layer_reads"]} layer reads, '
                              f'max {r["hottest"] or "?"} C', flush=True)
                break
            except TooHot as error:
                fewer = max(1, args.threads * 3 // 4)
                if fewer == args.threads:
                    sys.exit(f'too hot ({error}) even with one thread')
                args.threads = fewer
                print(f'{label}: reached {error}. Discarding this case, again with {fewer} threads for all')
        reference = results[(budgets[0], versions[0])][0]['hashes']
        med = lambda rs, k: statistics.median(r[k] for r in rs)
        each = lambda f: ' / '.join(f(v) for v in versions)
        for budget in budgets:
            of = {v: results[(budget, v)] for v in versions}
            base = of[versions[0]]
            wrong = [v for v in versions if not reference or any(r['hashes'] != reference for r in of[v])]
            if 'fast' in of:
                verdict.append((not wrong, med(of['new'], 'wall') / med(of['fast'], 'wall'), f'{label}, {budget} MiB'))
            rows.append([label, f'{budget}' + (' (best)' if budget == best else ''), args.threads,
                         *(f'{med(of[v], "wall"):.1f} ({min(r["wall"] for r in of[v]):.1f}-{max(r["wall"] for r in of[v]):.1f})' for v in versions),
                         each(lambda v: f'{med(base, "wall") / med(of[v], "wall"):.2f}x'),
                         each(lambda v: f'{med(base, "cpu") / med(of[v], "cpu"):.2f}x'),
                         f'{100 * med(base, "read_wall") / med(base, "wall"):.0f}%',
                         each(lambda v: str(of[v][0]['layer_reads'])),
                         each(lambda v: f'{max(r["peak_gb"] for r in of[v]):.2f}'),
                         each(lambda v: f'{max(r["hottest"] or 0 for r in of[v]):.0f}' if of[v][0]['hottest'] else '?'),
                         f'{len(reference)} files, {base[0]["nonempty"]} not empty, ' + ('DIFFERENT: ' + ', '.join(wrong) if wrong else 'SAME')])
            for version, runs in of.items():
                for r in runs:
                    everything.append({k: v for k, v in r.items() if k != 'hashes'} | dict(
                        case=label, budget_mib=budget, version=version, threads=args.threads, digest=digest(r['hashes'])))
        names = ' / '.join(versions)
        header = ['Case', 'Budget MiB', 'Threads', *(f'{v} s, median (range)' for v in versions), f'Wall gain {names}',
                  f'CPU gain {names}', 'old: reading', f'Layer reads {names}', f'Peak GB {names}', f'Max C {names}', 'Grids']
        table = '\n'.join('| ' + ' | '.join(map(str, row)) + ' |' for row in [header, ['---'] * len(header), *rows])
        (args.work / 'results.md').write_text(table + '\n')
        (args.work / 'results.json').write_text(json.dumps(everything, indent=1))
    print('\n' + table)
    share = 3 + len(versions) + 2
    for r in rows:
        if r[0].startswith('xz') and r[1].startswith('2000'):
            print(f'\nSTOP RULE: reading is {r[share]} of the old time on the XZ layer at 2000 MiB '
                  f'({"go on" if int(r[share][:-1]) >= 40 else "below 40%"})')
    if verdict:
        worst = min(gain for _, gain, _ in verdict)
        median = statistics.median(gain for _, gain, _ in verdict)
        good = all(same for same, _, _ in verdict) and median >= 1.25
        text = (f'THIRD COMMIT (fast): {"KEEP" if good else "DROP"}: {median:.2f}x over new (median of {len(verdict)} cases, '
                f'lowest {worst:.2f}x), grids {"all the same" if all(v[0] for v in verdict) else "NOT the same"}')
        print('\n' + text)
        with open(args.work / 'results.md', 'a') as f:
            f.write('\n' + text + '\n')
    if any('DIFFERENT' in r[-1] for r in rows):
        sys.exit('FAIL: grid files differ')


def extra_index(extra):
    return int(extra[extra.index('--part-id') + 1])


if __name__ == '__main__':
    main()
