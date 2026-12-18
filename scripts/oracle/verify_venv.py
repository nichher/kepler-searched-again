#!/usr/bin/env python3
"""Verify an installed venv against the RECORD hashes of its wheels (run with the SYSTEM python3, never the venv's).
usage: verify_venv.py VENV_DIR      exit 0 = every recorded file exists with the recorded sha256 and nothing executable
is unrecorded; exit 1 = tampered/incomplete (prints the first problems).
Checked: each <site-packages>/*.dist-info/RECORD entry that carries a hash; unrecorded .py/.pth/.so/.pyd files
(a planted .pth or sitecustomize.py runs at interpreter start); pyvenv.cfg is not trusted (not hashed) but only
'include-system-site-packages = false' is accepted.
"""
import base64, csv, glob, hashlib, os, sys

SKIP_DIRS = {'__pycache__'}
EXEC_EXT = ('.py', '.pth', '.so', '.pyd', '.pyx')


def digest(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for blk in iter(lambda: f.read(1 << 20), b''):
            h.update(blk)
    return base64.urlsafe_b64encode(h.digest()).rstrip(b'=').decode()


def main(venv):
    sps = sorted({os.path.realpath(p) for p in glob.glob(os.path.join(venv, 'lib*', 'python*', 'site-packages'))})
    if not sps:
        print('no site-packages under', venv); return 1
    cfg = os.path.join(venv, 'pyvenv.cfg')
    try:
        txt = open(cfg).read().replace(' ', '')
    except OSError:
        print('no pyvenv.cfg'); return 1
    if 'include-system-site-packages=true' in txt.lower():
        print('pyvenv.cfg enables system site-packages'); return 1
    bad, recorded, nfiles = [], set(), 0
    for sp in sps:
        recs = glob.glob(os.path.join(sp, '*.dist-info', 'RECORD'))
        if not recs:
            bad.append(f'{sp}: no dist-info RECORD at all')
        for rec in recs:
            for row in csv.reader(open(rec, newline='')):
                if not row:
                    continue
                rel, h = row[0], (row[1] if len(row) > 1 else '')
                p = os.path.normpath(os.path.join(sp, rel))
                recorded.add(p)
                if not h:
                    continue
                algo, _, want = h.partition('=')
                nfiles += 1
                if algo != 'sha256' or not os.path.isfile(p):
                    bad.append(f'missing or odd hash: {p}'); continue
                if digest(p) != want:
                    bad.append(f'hash mismatch: {p}')
        for root, dirs, files in os.walk(sp):
            dirs[:] = [d for d in dirs if d not in SKIP_DIRS]
            for fn in files:
                p = os.path.join(root, fn)
                if fn.endswith(EXEC_EXT) and p not in recorded:
                    bad.append(f'unrecorded executable file: {p}')
    for b in bad[:10]:
        print('VENV TAMPERED:', b)
    if bad:
        print(f'{len(bad)} problems'); return 1
    print(f'venv verified: {nfiles} hashed files in {len(sps)} site-packages')
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1]))
