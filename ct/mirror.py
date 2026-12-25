"""Copies the raw frames of one scan from the public bucket to the disk (240 GB), or says that they do not fit.  python mirror.py DIR"""
import os, sys, time, json, shutil, urllib.parse, urllib.request
from concurrent.futures import ThreadPoolExecutor
import zio
PRE = 'PHerc0500P2/projections/20250720125517/'; D = sys.argv[1]; L = zio.ls(PRE); tot = sum(s for _, s in L); os.makedirs(D, exist_ok=True); free = shutil.disk_usage(D).free
if free < tot + 60e9: print('disk too small: %.0f GB free, %.0f needed; the tool will stream' % (free / 1e9, tot / 1e9)); sys.exit(2)
t0 = time.time(); got = [0, 0]
def one(a):
    k, s = a; f = D + '/' + k[len(PRE):]; os.makedirs(os.path.dirname(f), exist_ok=True)
    if os.path.exists(f) and os.path.getsize(f) == s: got[0] += s; got[1] += 1; return
    for t in range(8):
        try:
            with urllib.request.urlopen(zio.U + urllib.parse.quote(k), timeout=120) as r, open(f + '.part', 'wb') as o: shutil.copyfileobj(r, o, 4 << 20)
            if os.path.getsize(f + '.part') == s: os.replace(f + '.part', f); break
        except Exception as e: print('again', k[-30:], repr(e)[:80], flush=True); time.sleep(2 ** t)
    else: raise RuntimeError('could not fetch ' + k)
    got[0] += s; got[1] += 1
    if got[1] % 20 == 0: print('%d of %d files, %.0f GB, %.0f MB/s' % (got[1], len(L), got[0] / 1e9, got[0] / 1e6 / (time.time() - t0)), flush=True)
with ThreadPoolExecutor(24) as ex: list(ex.map(one, sorted(L, key=lambda a: a[1])))
print('all %d files, %.0f GB in %.0f s' % (len(L), tot / 1e9, time.time() - t0))
