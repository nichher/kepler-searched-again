#!/usr/bin/env python3
"""One table from all render.json files, and the verdict by a rule fixed before the first run."""
import json, statistics, sys
from pathlib import Path
rows = [r for p in sorted(Path(sys.argv[1]).rglob('render.json')) for r in json.loads(p.read_text())]
print('| Segment | Store | Stored as | Layers | Wall old / patched s | Gain | CPU gain | Pixels |\n|---|---|---|---|---|---|---|---|')
for r in rows:
    m = {v: statistics.median(x['wall'] for x in r['runs'][v]) for v in ('old', 'new')}
    print(f"| {r['case']} | {r['store']} | {r['compressor']} | {r['layers']} | {m['old']:.2f} / {m['new']:.2f} | {r['wall_gain']:.2f}x | {r['cpu_gain']:.2f}x | {'same' if r['same'] else 'DIFFERENT'} |")
gain = lambda test: statistics.median([r['wall_gain'] for r in rows if test(r)] or [float('nan')])
shuffled = lambda r: r['compressor'].startswith('blosc') and r['compressor'].endswith('shuffle 1')
raw, ct = gain(lambda r: r['store'] == 'ct' and r['compressor'] == 'none'), gain(lambda r: r['store'] == 'ct' and shuffled(r))
one, stack = gain(lambda r: shuffled(r) and r['layers'] == 1), gain(lambda r: shuffled(r) and r['layers'] > 1)
print(f'\nMedian gain: uncompressed CT scans {raw:.2f}x; CT scans stored with shuffled Blosc {ct:.2f}x; all shuffled Blosc stores, 1 layer {one:.2f}x, stacks of 33 and 65 {stack:.2f}x.')
print('\n**Rule, fixed before the first run: more than a footnote only if stacks gain at least 1.2x on shuffled stores: ' + ('REACHED' if stack >= 1.2 else 'NOT reached, a footnote') + '.**')
if len({r['case'] for r in rows}) < 5 or not all(r['same'] for r in rows):
    sys.exit('a case is missing or pixels differ')
