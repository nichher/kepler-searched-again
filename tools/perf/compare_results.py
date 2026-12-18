#!/usr/bin/env python3
"""Compare two directories of per-star result files (scripts/star_common.sh format) ignoring timings only.
Usage: compare_results.py DIR_A DIR_B [LABEL]. Exit 1 on any difference.
Dropped before comparing: the status line's seconds and memory fields, the star line's whiten_s / fold_s /
gpu_wait_s, and the last field of fold lines (GPU kernel milliseconds). Everything else must match as text:
fold / peak / tce / best / injmes / inj / check lines, statuses, failure reasons. Also reports TCE counts and
the largest MES difference (0 when the text matches)."""
import os, re, sys


def canon(path):
    out = []
    for ln in open(path, errors='replace').read().split('\n'):
        f = ln.split()
        if not f:
            continue
        if f[0] == 'status':
            ln = re.sub(r'\b(download|stitch|search|cdpp1|total|tps) [0-9.]+', r'\1 T', ln)
            ln = re.sub(r'rss_mb octave \S+( search \S+)?', 'rss_mb', ln)
        elif f[0] == 'star':
            ln = re.sub(r'\b(whiten_s|fold_s|gpu_wait_s|search_s) [0-9.]+', r'\1 T', ln)
        elif f[0] == 'fold' and len(f) == 11:
            ln = ' '.join(f[:10])
        out.append(ln)
    return out


def mes(lines, key):
    return [(l.split()[1:4], float(l.split()[4 if key == 'tce' else 3])) for l in lines if l.split()[0] == key and len(l.split()) > 4
            and re.match(r'^-?[0-9.]+$', l.split()[4 if key == 'tce' else 3])]


a, b = sys.argv[1], sys.argv[2]
label = sys.argv[3] if len(sys.argv) > 3 else ''
fa, fb = set(os.listdir(a)), set(os.listdir(b))
both = sorted(fa & fb)
diff = ok = searched = ntce = nfold = 0
maxd = 0.0
for n in both:
    ca, cb = canon(os.path.join(a, n)), canon(os.path.join(b, n))
    searched += bool(ca) and ca[0].split()[2:3] == ['ok']
    ntce += sum(1 for l in ca if l.startswith('tce '))
    nfold += sum(1 for l in ca if l.startswith('fold '))
    if ca == cb:
        ok += 1
    else:
        diff += 1
        if diff <= 3:
            bad = [(x, y) for x, y in zip(ca, cb) if x != y][:2]
            print(f'  DIFF {n}: {len(ca)} vs {len(cb)} lines; first: {bad}')
    for key in ('tce', 'fold'):
        for (ka, va), (kb, vb) in zip(mes(ca, key), mes(cb, key)):
            maxd = max(maxd, abs(va - vb))
print(f'COMPARE {label}: {len(both)} files in both ({len(fa - fb)} only in A, {len(fb - fa)} only in B); status ok {searched}; '
      f'identical {ok}, different {diff}; tce lines {ntce}, fold lines {nfold}, max |MES difference| {maxd:g}')
sys.exit(1 if diff or fa != fb else 0)
