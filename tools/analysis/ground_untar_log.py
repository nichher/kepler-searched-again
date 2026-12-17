#!/usr/bin/env python3
"""Extract the data tarball that ground-fetch-oracle.yml prints into its job log.
Usage: ground_untar_log.py JOB_LOG_FILE OUTDIR"""
import base64, io, re, sys, tarfile
log, out = sys.argv[1], sys.argv[2]
lines, on = [], False
for ln in open(log, errors='replace'):
    s = re.sub(r'^\S+Z ', '', ln.rstrip('\n'))
    if s == 'GROUND-TAR-BEGIN':
        on, lines = True, []
    elif s == 'GROUND-TAR-END':
        on = False
    elif on:
        lines.append(s.strip())
data = base64.b64decode(''.join(lines))
with tarfile.open(fileobj=io.BytesIO(data), mode='r:gz') as t:
    for m in t.getmembers():
        if m.name.startswith('/') or '..' in m.name.split('/') or not (m.isfile() or m.isdir()):
            raise SystemExit(f'unsafe member {m.name}')
    t.extractall(out)
print(f'{len(data)} bytes extracted to {out}')
