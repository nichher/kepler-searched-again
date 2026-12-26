"""figure.py bars RESULTS OUT.png        figure.py slice VOLUME WORKDIR PATCHES.json OUT.png NAME"""
import json, sys
from pathlib import Path
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, numpy as np
sys.path.insert(0, str(Path(__file__).parent)); import story
plt.rcParams.update({'font.size': 11, 'axes.spines.top': False, 'axes.spines.right': False})
OLD, NEW = '#8a8f98', '#0b6e8a'


def bars(results, out):
    rows = []
    for s, n in (('0332', 'PHerc0332'), ('paris4', 'PHercParis4')):
        g = story.totals(results, s); both = [d for d in ('xy', 'xz', 'yz') if g['old'][d] and g['new'][d]]
        if both: rows.append((n + ('' if len(both) == 3 else f"\nonly {', '.join(both)}"), *(sum(g[v][d] for d in both) / 60 for v in ('old', 'new'))))
    fig, axes = plt.subplots(len(rows), 1, figsize=(7.5, 1.5 * len(rows) + .5), squeeze=False, layout='constrained')
    for ax, (n, a, b) in zip(axes[:, 0], rows):
        ax.barh([1, 0], [a, b], color=[OLD, NEW], height=.62); ax.set_yticks([1, 0], ['before', 'after']); ax.set_title(n, loc='left', fontsize=11); ax.set_xlim(0, a * 1.15)
        for y, v, t in ((1, a, f'{a:.1f} min'), (0, b, f'{b:.1f} min ({a / b:.1f}x)')): ax.text(v + a * .01, y, t, va='center')
    axes[-1, 0].set_xlabel('minutes for all normal grids, 2000 MiB budget, 16 vCPU'); fig.savefig(out, dpi=160)


def slice_(volume, work, patches, out, name):
    import numcodecs; from PIL import Image
    volume = Path(volume); rows = json.loads(Path(patches).read_text()); best = next(r for r in rows if 'alone_seconds' in r); xyz = {}
    for run, r in best['runs'].items():
        if r['path']: xyz[run] = np.stack([np.asarray(Image.open(Path(r['path']) / f'{a}.tif')) for a in 'xyz'])
    x, y, z = xyz['a']; level = int(np.median(z[x > 0])); head = json.loads((volume / '0/.zarray').read_text()); c = head['chunks']; codec = numcodecs.get_codec(head['compressor'])

    def cut(p):                      # where the mesh crosses the slice, along its rows and columns
        pts = []
        for a in (p, p.transpose(0, 2, 1)):
            u, v = a[:, :, :-1], a[:, :, 1:]; ok = (u[0] > 0) & (v[0] > 0) & ((u[2] - level) * (v[2] - level) <= 0) & (u[2] != v[2]); f = (level - u[2][ok]) / (v[2][ok] - u[2][ok]); pts.append(np.stack([u[k][ok] + f * (v[k][ok] - u[k][ok]) for k in (0, 1)]))
        return np.concatenate(pts, 1)
    old, new = cut(xyz['a']), cut(xyz.get('b', xyz['a'])); m = 60; x0, y0 = (int(max(0, old[k].min() - m)) for k in (0, 1)); x1, y1 = (int(old[k].max() + m) for k in (0, 1)); side = max(x1 - x0, y1 - y0, 200); x1, y1 = min(x0 + side, head['shape'][2]), min(y0 + side, head['shape'][1])
    image = np.zeros((y1 - y0, x1 - x0), 'u1')
    for cy in range(y0 // c[1], (y1 - 1) // c[1] + 1):
        for cx in range(x0 // c[2], (x1 - 1) // c[2] + 1):
            path = volume / '0' / str(level // c[0]) / str(cy) / str(cx)
            if not path.exists(): continue
            a = np.frombuffer(codec.decode(path.read_bytes()), 'u1').reshape(c)[level % c[0]]; ya, yb, xa, xb = max(y0, cy * c[1]), min(y1, (cy + 1) * c[1]), max(x0, cx * c[2]), min(x1, (cx + 1) * c[2]); image[ya - y0:yb - y0, xa - x0:xb - x0] = a[ya - cy * c[1]:yb - cy * c[1], xa - cx * c[2]:xb - cx * c[2]]
    fig, axes = plt.subplots(1, 2, figsize=(10, 5.4), layout='constrained')
    for ax, p, t, col in ((axes[0], old, 'grids made before the change', '#e07a1f'), (axes[1], new, 'grids made after the change', '#e07a1f')):
        ax.imshow(255 - (image > 0) * 70, cmap='gray', vmin=0, vmax=255, extent=(x0, x1, y1, y0), interpolation='nearest'); ax.scatter(*p, s=3, color=col, linewidths=0); ax.set_title(t, fontsize=11); ax.set_xticks([]); ax.set_yticks([]); [s.set_visible(False) for s in ax.spines.values()]
    fig.suptitle(f"{name}, slice z = {level}: surface prediction (grey) and the traced patch (orange). Mesh identical: {'yes' if best.get('same_b') else 'NO'}", fontsize=11); fig.savefig(out, dpi=150)


{'bars': bars, 'slice': slice_}[sys.argv[1]](*sys.argv[2:])
