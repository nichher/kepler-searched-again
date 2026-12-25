#!/usr/bin/env python3
"""Run every build under perf and say where the time goes. Started by profile.sh.

Every sample is resolved to the innermost inlined function (addr2line -i), then
put in one group by the functions it was inlined into. Groups marked "library"
are code outside villa. "Without work" is thread time without CPU use plus the spin
loops of the OpenMP runtime: threads x wall - CPU + spin. It also counts time taken
by other programs, so run nothing else beside it.
"""
import argparse, bisect, collections, json, os, re, resource, shutil, subprocess, sys, time
from pathlib import Path

LAYERS = {'xy': (0, 50), 'xz': (1, 21), 'yz': (2, 21)}
# First match wins; tested against every name in the inline chain, then the library's file.
GROUPS = [
    ('OpenMP runtime (spin, barrier)', True, r'^(gomp_|GOMP_|do_spin|do_wait|cpu_relax|__kmp)|/lib(gomp|i?omp)'),
    ('decompression: blosc + zstd', True, r'ZSTD_|HUF_|FSE_|blosc|/lib(blosc2?|zstd|lz4)'),
    ('scatter to slices (old)', False, r'distributeChunk|fillBinarySliceBatch'),
    ('pack to bits (new)', False, r'BinaryChunkLayer::(pack|trim|BinaryChunkLayer)|BinaryChunkLayer\('),
    ('unpack bits to a slice (new)', False, r'BinaryChunkLayer::(draw|occupied)'),
    ('thinning: distance transform', False, r'distance::|::manhattan|rowRuns|skipBytes'),
    ('thinning: seed detection', False, r'thinning::detail::prepare|prepare\(unsigned char'),
    ('thinning: path tracing', False, r'thinning::'),
    ('grid: save', False, r'GridStore.*save|LineSegList|GridStoreImpl::save'),
    ('grid: populate', False, r'populate_normal_grid|GridStore'),
    ('OpenCV', True, r'^cv::|/libopencv'),
    ('kernel (page faults, file reads)', True, r'\[kernel|\[k\]'),
    ('memory copy, fill, allocation', True, r'mem(cpy|move|set)|malloc|free|_int_|operator new|/libc\.so|/ld-linux'),
    ('zarr reader (vc_reader)', False, r'^vcr::|/libvc_reader'),
]


def sh(command, **kw):
    return subprocess.run(command, capture_output=True, text=True, errors='replace', **kw).stdout


def exec_offset(path):
    """Virtual address minus file offset of the executable segment."""
    for line in sh(['readelf', '-lW', path]).splitlines():
        p = line.split()
        if p and p[0] == 'LOAD' and 'E' in ''.join(p[6:-1]):
            return int(p[2], 16) - int(p[1], 16)
    return 0


def resolve(path, addresses):
    """address -> [innermost function, ..., outermost]"""
    if not os.path.isfile(path):
        return {}
    out = sh(['addr2line', '-Cfiap', '-e', path], input='\n'.join(hex(a) for a in addresses))
    result, current = {}, None
    for line in out.splitlines():
        m = re.match(r'0x([0-9a-f]+): (.*)', line)
        if m:
            current = result.setdefault(int(m.group(1), 16), [])
            line = m.group(2)
        name = re.sub(r'^\s*\(inlined by\)\s*', '', line)
        name = re.sub(r' at \S+(:\S+)?( \(discriminator \d+\))?$', '', name)
        if current is not None:
            current.append(name)
    return result


def has_symbols(path):
    """Stripped libraries only offer their exported names, and the nearest one misleads."""
    return bool(re.search(r'\.(symtab|debug_info)', sh(['readelf', '-SW', path])))


def classify(chain, dso):
    for name, library, pattern in GROUPS:
        if any(re.search(pattern, c) for c in chain) or re.search(pattern, dso):
            return name, library
    return ('other library', True) if '.so' in dso else ('tool: other', False)


def short(name):
    name = re.sub(r'\(anonymous namespace\)::', '', name)
    name = re.sub(r'\[clone.*', '', name)
    depth, out = 0, ''
    for ch in name:                       # drop template and call arguments
        if ch in '<(': depth += 1
        elif ch in '>)': depth -= 1
        elif depth == 0: out += ch
    return out.strip()[:70] or name[:70]


def profile(args, version, binary, volume, axis, index):
    out, data = args.work / 'prof_out', args.work / 'perf.data'
    shutil.rmtree(out, ignore_errors=True)
    meta = json.loads((volume / '0/.zarray').read_text())
    parts = -(-meta['shape'][LAYERS[axis][0]] // meta['chunks'][LAYERS[axis][0]])
    command = [str(binary), 'generate', '-i', str(volume), '-o', str(out), '--direction', axis,
               '--num-parts', str(parts), '--part-id', str(index), '--prune-min-length-px', '20',
               '--chunk-budget-mib', str(args.budget), '--metrics-json', str(out) + '.json']
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    start = time.perf_counter()
    r = subprocess.run([args.perf, 'record', '-q', '-F', str(args.rate), '-e', args.event, '-o', str(data), '--', *command],
                       env=dict(os.environ, OMP_NUM_THREADS=str(args.threads)), stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)
    wall = time.perf_counter() - start
    if r.returncode:
        sys.exit(r.stderr)
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    cpu = after.ru_utime + after.ru_stime - before.ru_utime - before.ru_stime
    system = after.ru_stime - before.ru_stime
    metrics = json.loads(Path(str(out) + '.json').read_text())['directions'][0]['timings']
    maps, samples, kernel = [], collections.Counter(), 0
    text = subprocess.Popen([args.perf, 'script', '-i', str(data), '--show-mmap-events', '-F', 'ip,sym,event,comm'],
                            stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True, errors='replace')
    for line in text.stdout:
        m = re.search(r'MMAP2? .*\[0x([0-9a-f]+)\((0x[0-9a-f]+)\) @ (0x[0-9a-f]+|0)[^\]]*\]: \S*x\S* (\S+)', line)
        if m:
            maps.append((int(m.group(1), 16), int(m.group(2), 16), int(m.group(3), 16), m.group(4)))
            continue
        m = re.search(r'\s([0-9a-f]{6,16})\s+(\S.*)?$', line)
        if m:
            samples[int(m.group(1), 16)] += 1
    maps.sort()
    starts = [m[0] for m in maps]
    by_file, where, total = collections.defaultdict(set), {}, sum(samples.values())
    offsets = {}
    for ip in samples:
        if ip >= 1 << 63:
            where[ip] = ('[kernel]', 0)
            continue
        i = bisect.bisect_right(starts, ip) - 1
        if i >= 0 and ip < maps[i][0] + maps[i][1]:
            path = maps[i][3]
            if path not in offsets:
                offsets[path] = exec_offset(path) if os.path.isfile(path) else 0
            address = ip - maps[i][0] + maps[i][2] + offsets[path]
            by_file[path].add(address)
            where[ip] = (path, address)
        else:
            where[ip] = ('[unknown]', 0)
    keep = {path: has_symbols(path) or '/libc.so' in path for path in by_file}
    names = {path: resolve(path, sorted(a)) if keep[path] else {} for path, a in by_file.items()}
    groups, functions = collections.Counter(), collections.Counter()
    library = {}
    for ip, n in samples.items():
        path, address = where[ip]
        chain = names.get(path, {}).get(address, []) or ['[kernel]' if path == '[kernel]' else '?']
        group, lib = classify(chain, path)
        library[group] = lib
        groups[group] += n
        inner = chain[0] if chain[0] != '??' else '? in ' + Path(path).name
        # libstdc++ helpers say little on their own: name the first caller outside std.
        if path in keep and not keep[path]:
            inner, chain = f'(inside {Path(path).name}, no symbols)', []
        named = next((c for c in chain if not re.match(r'(std::|__gnu|operator|unsigned|bool|char|void std)', c)), inner)
        functions[(short(named), group)] += n
    shutil.rmtree(out, ignore_errors=True)
    data.unlink()
    read = metrics.get('read_chunk', {}).get('total_seconds', 0)
    # User-only sampling misses kernel time: take it from rusage.
    scale = (cpu if args.event.endswith(':u') is False else cpu - system) / max(total, 1)
    seconds = {g: n * scale for g, n in groups.items()}
    if args.event.endswith(':u'):
        seconds['kernel (page faults, file reads)'] = system
        library['kernel (page faults, file reads)'] = True
    spin = seconds.get('OpenMP runtime (spin, barrier)', 0)
    slots = args.threads * wall
    thin = sum(metrics.get(k, {}).get('total_seconds', 0) for k in ('thinning', 'populate_grid', 'save_grid', 'preview_image'))
    return dict(version=version, wall=wall, cpu=cpu, samples=total, seconds=seconds, library=library,
                waiting=max(0, slots - cpu + spin) / slots, read_wall=read,
                slice_wall=wall - read, slice_busy=thin / max(1e-9, args.threads * (wall - read)),
                functions=[(f, g, n * scale) for (f, g), n in functions.most_common(10)], stages=metrics)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--perf', default='perf'); ap.add_argument('--event', default='cycles')
    ap.add_argument('--work', type=Path, required=True)
    ap.add_argument('--threads', type=int, default=8); ap.add_argument('--budget', type=int, default=2000)
    ap.add_argument('--rate', type=int, default=499); ap.add_argument('--layers', default='xy,xz')
    ap.add_argument('--old', type=Path); ap.add_argument('--new', type=Path)
    ap.add_argument('--fast', type=Path); ap.add_argument('--versions', default='old,new,fast')
    ap.add_argument('--volume', type=Path); ap.add_argument('--index', type=int, help='chunk layer, default 50 (xy) or 21')
    args = ap.parse_args()
    args.work = args.work.expanduser().resolve()
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import bench
    tools = bench.find_tools(args)
    volume = args.volume or args.work / '0211.zarr'
    if not (volume / '0/.zarray').exists():
        sys.exit('no data: run bench.py once first')
    text = [f'perf event {args.event}, {args.threads} threads, budget {args.budget} MiB. Seconds are CPU seconds.\n']
    for axis in args.layers.split(','):
        index = args.index if args.index is not None else LAYERS[axis][1]
        runs = [profile(args, v, binary, volume, axis, index) for v, binary in tools.items()]
        text.append(f'\n## {axis} layer {index}\n\n| | ' + ' | '.join(tools) + ' |\n|---|' + '---|' * len(tools))
        cell = lambda s, r: f'{s:.1f} s ({100 * s / r["cpu"]:.0f}%)'
        rows = [('Wall', *(f'{r["wall"]:.1f} s' for r in runs)), ('CPU, all threads', *(f'{r["cpu"]:.1f} s' for r in runs)),
                ('Threads without work or CPU', *(f'{100 * r["waiting"]:.0f}% of thread time' for r in runs)),
                ('Reading phase, wall', *(f'{r["read_wall"]:.1f} s' for r in runs)),
                ('Slice phase, wall', *(f'{r["slice_wall"]:.1f} s' for r in runs)),
                ('Threads busy in slice phase', *(f'{100 * r["slice_busy"]:.0f}%' for r in runs))]
        libs = {g: lib for r in runs for g, lib in r['library'].items()}
        for g in sorted(libs, key=lambda g: -max(r['seconds'].get(g, 0) for r in runs)):
            rows.append((g + (' [library]' if libs[g] else ''), *(cell(r['seconds'].get(g, 0), r) for r in runs)))
        for name, want in (('**All library code**', True), ("**villa's own code**", False)):
            rows.append((name, *(cell(sum(s for g, s in r['seconds'].items() if libs[g] is want), r) for r in runs)))
        text += ['| ' + ' | '.join(r) + ' |' for r in rows]
        for r in runs:
            text.append(f'\nTop 10 functions, {r["version"]} ({r["samples"]} samples):\n\n| Function | Group | CPU s | Share |\n|---|---|---|---|')
            text += [f'| `{f}` | {g} | {s:.1f} | {100 * s / r["cpu"]:.0f}% |' for f, g, s in r['functions']]
    (args.work / 'profile.md').write_text('\n'.join(text) + '\n')
    print('\n'.join(text))


if __name__ == '__main__':
    main()
