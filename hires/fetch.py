"""Fetch public Keck/HIRES raw frames from the Keck Observatory Archive, anonymously, one at a time with a pause. Restartable; prints counts only."""
import os, shutil, sys, time, urllib.parse, urllib.request
GET = 'https://koa.ipac.caltech.edu/cgi-bin/getKOA/nph-getKOA?return_mode=json&filehand='
L = [l.split() for l in open(sys.argv[1])]; D = sys.argv[2]; os.makedirs(D, exist_ok=True); t0 = time.time(); new = size = bad = row = 0
for i, (k, h) in enumerate(L):
    p = os.path.join(D, k + '.fits')
    if not os.path.exists(p):
        if size > 11e9 or os.path.isdir('/mnt/c') and shutil.disk_usage('/mnt/c').free < 28e9: sys.exit(f'stopped at the disk limit ({new} fetched, {size / 1e9:.1f} GB)')
        for t in range(4):
            try:
                time.sleep(0.5 if t == 0 else 20 * 2 ** t)
                d = urllib.request.urlopen(urllib.request.Request(GET + urllib.parse.quote(h), headers={'User-Agent': 'iodine-c (public archive access)'}), timeout=300).read()
                if d[:6] == b'SIMPLE': break
                d = None
            except OSError as e: d = None; print('retry', type(e).__name__, flush=True)
        if d is None:
            bad += 1; row += 1
            if row >= 5: sys.exit(f'stopped: five files in a row failed ({new} fetched)')
            continue
        open(p + '.part', 'wb').write(d); os.replace(p + '.part', p); new += 1; size += len(d); row = 0
    if (i + 1) % 50 == 0 or i + 1 == len(L): print(f'{i + 1}/{len(L)} done, {new} new, {size / 1e9:.2f} GB, {bad} failed, {time.time() - t0:.0f} s', flush=True)
sys.exit(1 if bad else 0)
