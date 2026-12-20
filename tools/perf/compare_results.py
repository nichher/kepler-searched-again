#!/usr/bin/env python3
"""Compare two directories of per-star result files (scripts/star_common.sh format) ignoring timings only.
Usage: compare_results.py DIR_A DIR_B [LABEL] [--dump DUMP_A DUMP_B]. Exit 1 on any difference.

Result files: dropped before comparing: the status line's seconds and memory fields, the star line's whiten_s /
fold_s / gpu_wait_s, and the last field of fold lines (GPU kernel milliseconds). Everything else must match as
text: fold / peak / tce / best / injmes / inj / check lines, statuses, failure reasons. NOTE these lines print MES
with 4 decimals and only the extrema of each fold, so on their own they cannot show bit-identity.

--dump: also compare, byte for byte, the KR_DUMP files of the two runs (tools/kr_search.cu: FNV-1a hashes of every
period's float32 max MES / min MES / lag per pass and duration, extrema with %.9g / %.17g, optionally every
period's raw bits with KR_DUMP_ARRAYS=1). A star counts as bit-identical only if its dump matches exactly; a star
with a dump on one side only, or no dump on either side, is a difference (a missing dump proves nothing).
Also reports TCE counts and the largest MES difference of the printed lines."""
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


def compare_dumps(da, db):
    """-> (n_identical, [(name, reason)]) over the union of the file names of the two dump directories."""
    fa, fb = set(os.listdir(da)), set(os.listdir(db))
    same, bad = 0, []
    for n in sorted(fa | fb):
        if n not in fa or n not in fb:
            bad.append((n, 'dump only in ' + ('B' if n not in fa else 'A')))
            continue
        la = open(os.path.join(da, n), 'rb').read().split(b'\n')
        lb = open(os.path.join(db, n), 'rb').read().split(b'\n')
        if len(la) <= 1 or not any(la):
            bad.append((n, 'empty dump (proves nothing)'))
        elif la == lb:
            same += 1
        else:
            k = next((i for i, (x, y) in enumerate(zip(la, lb)) if x != y), min(len(la), len(lb)))
            bad.append((n, f'line {k + 1} differs ({len(la)} vs {len(lb)} lines): '
                           f'{(la[k] if k < len(la) else b"<end>")[:160]!r} vs {(lb[k] if k < len(lb) else b"<end>")[:160]!r}'))
    return same, bad


def main(argv):
    dump = None
    if '--dump' in argv:
        i = argv.index('--dump')
        if len(argv) < i + 3:
            sys.exit('--dump needs two directories')
        dump = (argv[i + 1], argv[i + 2]); argv = argv[:i] + argv[i + 3:]
    a, b = argv[1], argv[2]
    label = argv[3] if len(argv) > 3 else ''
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
    rc = 1 if diff or fa != fb else 0
    if dump:
        same, bad = compare_dumps(*dump)
        for n, why in bad[:5]:
            print(f'  DUMP DIFF {n}: {why}')
        print(f'BITS {label}: {same} dumps bit-identical, {len(bad)} different or missing '
              f'(per-period float32 MES / min MES / lag hashes, %.9g extrema)')
        if bad or not same:
            rc = 1
    return rc


if __name__ == '__main__':
    sys.exit(main(sys.argv))
