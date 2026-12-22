"""One night of public Keck/HIRES standard-star frames: anonymous KOA download, PypeIt calibration (green chip), extraction, co-add.
usage: python one_night.py NIGHT OUTDIR"""
import json, os, sys, shutil
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H)
from hiresrv import night as N, coadd
n, out = sys.argv[1:3]; job = [j for j in json.load(open(H + '/jobs.json')) if j['night'] == n][0]; root = out + '/work'
os.makedirs(root + '/pypeit', exist_ok=True); os.makedirs(out + '/result', exist_ok=True)
ids = [k for v in job['stars'].values() for k in v]
files = {os.path.basename(f)[:-5]: f for f in N.process_night(n, ids, root, log=lambda m: print(m, flush=True), borrow_ok=False)}
for st, k in job['stars'].items():
    f = [files[i] for i in k if i in files]
    if not f: print('NO FRAMES', st); continue
    coadd.coadd(f, f'{out}/result/{st}_{n}_0.fits') if st != 'check' else shutil.copy(f[0], f'{out}/result/check_{k[0]}.fits')
    print(st, len(f), 'of', len(k), 'frames')
shutil.copy(f'{root}/pypeit/{n}/wave_residuals.json', f'{out}/result/wave_{n}.json')
