"""Unchanged vc_tomography against the patched one on a real scan: same bits, and how much faster. python proof.py OLD_TOOL NEW_TOOL
1. a run of 32 slices, box 512 x 320, three times each, order old new new old old new; 2. the same run with a box of 32 x 32: what is left is everything but the
backprojection; 3. three whole slices (30, 50, 70 % of the height), each program once. All cores for both. Slices are compared byte by byte and deleted."""
import os, sys, json, time, glob, shutil, subprocess, resource, hashlib, statistics as st
import c_run as R
OLD, NEW = sys.argv[1:3]; T = R.W + '/proof'; os.makedirs(T, exist_ok=True); os.makedirs(R.O + '/logs', exist_ok=True); R.ship_calibration(); N = os.cpu_count(); D = dict(cores=N, runs=[]); hs = lambda p: hashlib.sha256(open(p, 'rb').read()).hexdigest(); D['programs'] = dict(old=hs(OLD), new=hs(NEW))
def run(which, tag, opts):
    env = {k: v for k, v in os.environ.items() if not k.endswith('_NUM_THREADS')}; out = f'{T}/{tag}'; shutil.rmtree(out, ignore_errors=True); u = resource.getrusage(resource.RUSAGE_CHILDREN); t = time.time()
    with open(f'{R.O}/logs/proof_{tag}.log', 'w') as f: r = subprocess.run([OLD if which == 'old' else NEW, R.PROJ, '--device', 'cpu', '--cache_dir', R.W + '/cal', '--out_root', T, '--tag', tag, '--set', 'filters=paganin(delta_beta=1000)+unsharp(sigma=1.2,coeff=4)', *opts], stdout=f, stderr=subprocess.STDOUT, env=env, timeout=2000)
    s = time.time() - t; v = resource.getrusage(resource.RUSAGE_CHILDREN); assert r.returncode == 0, open(f'{R.O}/logs/proof_{tag}.log').read()[-1500:]
    F = sorted(glob.glob(out + '/**/*.tif*', recursive=True)); assert F, 'no slices written'; h = {os.path.relpath(p, out): hs(p) for p in F}; import tifffile; import numpy as np; a = tifffile.imread(F[0]); assert np.count_nonzero(a) > a.size // 10; shape = [len(F), *a.shape]; shutil.rmtree(out)
    D['runs'].append(dict(tag=tag, program=which, seconds=round(s, 1), cores_busy=round((v.ru_utime + v.ru_stime - u.ru_utime - u.ru_stime) / s, 1), shape=shape, type=str(a.dtype))); R.log(D['runs'][-1]); return h, s
def save(): R.put('PROOF.json', D)
def same(a, b, what):
    ok = bool(a.keys() == b.keys() and all(a[k] == b[k] for k in a)); D.setdefault('same_bits', {})[what] = dict(slices=len(a), same=ok, different=[k for k in a if b.get(k) != a[k]]); save(); return ok
def main():
    J = json.load(open(R.O + '/C_prep.json'))['slab']; x, y = (J['roi'][0] + J['roi'][1]) // 2, (J['roi'][2] + J['roi'][3]) // 2; z = J['z'][0] + 48; box = lambda w, h: ['--z', str(z), str(z + 32), '--chunk', '32', '--format', 'tiff', '--roi', *map(str, (x - w // 2, x + w // 2, y - h // 2, y + h // 2)), '--bbox', *map(str, (x - w // 2, x + w // 2, y - h // 2, y + h // 2))]
    run('new', 'warm', box(32, 32)); D['runs'].clear(); t = dict(old=[], new=[]); ref = None
    for i, w in enumerate(('old', 'new', 'new', 'old', 'old', 'new')):
        h, s = run(w, f'slab_{i}_{w}', box(512, 320)); t[w].append(s); ref = ref or h; same(ref, h, f'slab run {i} ({w}) against run 0 (old)'); D['slab_s'] = {k: [round(a, 1) for a in v] for k, v in t.items()}; save()
    rest = {w: [run(w, f'rest_{i}_{w}', box(32, 32))[1] for i in range(2)] for w in ('old', 'new')}; m = {k: st.median(v) for k, v in t.items()}; q = {k: st.median(v) for k, v in rest.items()}; D['all_but_backprojection_s'] = {k: [round(a, 1) for a in v] for k, v in rest.items()}; D['backprojection_s'] = {k: round(m[k] - q[k], 1) for k in m}; D['times_faster'] = dict(slab_run=round(m['old'] / m['new'], 2), backprojection=round((m['old'] - q['old']) / max(m['new'] - q['new'], 1e-3), 1)); save(); W_ = [run('new', 'whole_new', ['--fractions', '0.3', '0.5', '0.7'])]; W_.append(run('old', 'whole_old', ['--fractions', '0.3', '0.5', '0.7'])); same(W_[1][0], W_[0][0], 'three whole slices'); D['whole_slices_s'] = dict(new=round(W_[0][1], 1), old=round(W_[1][1], 1)); save(); D['times_faster']['three_whole_slices'] = round(W_[1][1] / W_[0][1], 2); D['verdict'] = 'SAME BITS' if all(v['same'] for v in D['same_bits'].values()) else 'DIFFERENT'; save(); R.log(D['verdict'], D['times_faster'], D['backprojection_s']); assert D['verdict'] == 'SAME BITS'
if __name__ == '__main__': main()
