#!/usr/bin/env python3
"""vc_render_tifxyz, unchanged against patched, on the cases that case.py wrote.
    python3 bench_render.py --old DIR --new DIR --layers 1,33,65 --reps 5 --out OUT CASEDIR...
DIR holds bin/, core/ and reader/ of a build. Runs alternate; the input is read into memory first.
Pixels, not files, are compared: the TIFF files of two runs of the SAME tool already differ.
Rendered images are deleted after each run. Exit code 1 if any pixel differs."""
import argparse, hashlib, json, os, platform, shutil, statistics, subprocess, sys, time
from pathlib import Path
import numpy as np
from PIL import Image
Image.MAX_IMAGE_PIXELS = None


def warm(folder):
    for path in folder.rglob('*'):
        if path.is_file():
            path.read_bytes()


def render(tool, volume, mesh, um, layers, threads, out):
    shutil.rmtree(out, ignore_errors=True)
    command = [str(tool / 'bin/vc_render_tifxyz'), '-v', str(volume), '-s', str(mesh), '--scale', '1', '-g', '0', '--num-slices', str(layers),
               '--voxel-size', str(um), '--voxel-unit', 'micrometer', '--allow-voxel-size-mismatch', '--tif-output', str(out)]
    start = time.perf_counter()
    with open(str(out) + '.log', 'w') as log:
        process = subprocess.Popen(command, stdout=log, stderr=log, env=dict(os.environ, OMP_NUM_THREADS=str(threads)))
        _, status, usage = os.wait4(process.pid, 0)
    wall = time.perf_counter() - start; process.returncode = os.waitstatus_to_exitcode(status)
    if process.returncode:
        sys.exit(f'{command} failed:\n' + Path(str(out) + '.log').read_text()[-3000:])
    digest, nonzero, size = hashlib.sha256(), 0, None
    files = sorted(out.glob('*.tif'))
    for path in files:
        a = np.asarray(Image.open(path)); size = a.shape; digest.update(repr((a.shape, a.dtype.str)).encode()); digest.update(a.tobytes()); nonzero += int(np.count_nonzero(a))
    if len(files) != layers or not nonzero:
        sys.exit(f'{len(files)} images for {layers} layers, {nonzero} non-zero pixels')
    shutil.rmtree(out)
    return dict(wall=wall, cpu=usage.ru_utime + usage.ru_stime, peak_gb=usage.ru_maxrss * 1024 / 1e9, sha=digest.hexdigest()[:16], size=size)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--old', type=Path, required=True); ap.add_argument('--new', type=Path, required=True)
    ap.add_argument('--layers', default='1,33,65'); ap.add_argument('--reps', type=int, default=5)
    ap.add_argument('--threads', type=int, default=os.cpu_count()); ap.add_argument('--out', type=Path, required=True)
    ap.add_argument('--remote-check', action='store_true', help='also render the full layer count from the URL: proves that no chunk is missing')
    ap.add_argument('cases', type=Path, nargs='+'); args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True); tools = dict(old=args.old.resolve(), new=args.new.resolve())
    rows, bad, med = [], False, statistics.median
    for folder in args.cases:
        info = json.loads((folder / 'case.json').read_text())
        counts = [int(n) for n in args.layers.split(',')]; reference = {}
        for layers in counts:
            runs = dict(old=[], new=[])
            for rep in range(args.reps):
                for v in (('old', 'new') if rep % 2 == 0 else ('new', 'old')):
                    warm(folder / 'vol.zarr')
                    runs[v].append(render(tools[v], folder / 'vol.zarr', folder / 'mesh', info['um'], layers, args.threads, args.out / 'tmp'))
            shas = {r['sha'] for v in runs.values() for r in v}; same = len(shas) == 1; bad |= not same; reference[layers] = min(shas)
            pick = lambda v, k, f: f(r[k] for r in runs[v])
            rows.append(dict(info, layers=layers, same=same, sha=sorted(shas), image=runs['old'][0]['size'], runs=runs, threads=args.threads,
                             wall_gain=pick('old', 'wall', med) / pick('new', 'wall', med), cpu_gain=pick('old', 'cpu', med) / pick('new', 'cpu', med),
                             fastest_gain=pick('old', 'wall', min) / pick('new', 'wall', min)))
            r = rows[-1]
            print(f"{r['case']} {r['store']} {layers} layers: wall {pick('old', 'wall', med):.2f} -> {pick('new', 'wall', med):.2f} s ({r['wall_gain']:.2f}x), "
                  f"cpu {pick('old', 'cpu', med):.2f} -> {pick('new', 'cpu', med):.2f} s, pixels {'SAME' if same else 'DIFFERENT'}", flush=True)
        if args.remote_check:
            url = 'https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/' + info['path'].rstrip('/')
            os.environ.setdefault('XDG_CACHE_HOME', str(args.out / 'cache')); os.environ['HOME'] = str(args.out / 'home'); (args.out / 'home').mkdir(exist_ok=True)
            r = render(tools['old'], url, folder / 'mesh', info['um'], counts[-1], args.threads, args.out / 'tmp')
            rows[-1]['remote_same'] = r['sha'] == reference[counts[-1]]; bad |= not rows[-1]['remote_same']
            print('render straight from the bucket:', 'SAME pixels' if rows[-1]['remote_same'] else 'DIFFERENT: the local copy lacks chunks', f"({r['wall']:.1f} s)", flush=True)
            for name in ('cache', 'home'):
                shutil.rmtree(args.out / name, ignore_errors=True)
    head = '| Segment | Store | Stored as | Layers | Image | Wall s old / patched, median (fastest) | Gain | CPU gain | Pixels |\n|---|---|---|---|---|---|---|---|---|\n'
    text = head
    for r in rows:
        w = {v: [x['wall'] for x in r['runs'][v]] for v in ('old', 'new')}
        text += (f"| {r['case']} | {r['store']} | {r['compressor']} | {r['layers']} | {r['image'][1]} x {r['image'][0]} | {med(w['old']):.2f} ({min(w['old']):.2f}) / "
                 f"{med(w['new']):.2f} ({min(w['new']):.2f}) | {r['wall_gain']:.2f}x | {r['cpu_gain']:.2f}x | {'same' if r['same'] else 'DIFFERENT'} |\n")
    text += f'\n{platform.platform()}, {args.threads} threads, {args.reps} runs each, alternating, input already in memory.\n'
    (args.out / 'render.md').write_text(text); (args.out / 'render.json').write_text(json.dumps(rows, indent=1)); print('\n' + text)
    sys.exit(bad)


main()
