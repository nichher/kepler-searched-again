"""Would have caught the first run's fault: c_run.py starts the reconstruction program through tool(); that program must get all cores although a_run.py sets one thread
for its own process. A stand-in program takes the thread number it is given, keeps that many processes busy and writes one tiny slice."""
import os, sys, json, stat, tempfile, shutil
T = tempfile.mkdtemp(); os.makedirs(T + '/o/logs'); os.makedirs(T + '/w/cal'); f = T + '/fake'
open(f, 'w').write('#!' + sys.executable + '''
import os, sys, time, json, multiprocessing as mp
def burn(_):
    t = time.time()
    while time.time() - t < 3: pass
if __name__ == '__main__':
    import numpy as np, tifffile
    a = sys.argv; d = a[a.index('--out_root') + 1] + '/' + a[a.index('--tag') + 1]; os.makedirs(d + '/float32'); n = int(os.environ.get('OMP_NUM_THREADS', 1)); print('threads', n)
    with mp.Pool(n) as p: p.map(burn, range(n))
    tifffile.imwrite(d + '/float32/z00000.tiff', np.zeros((4, 4), np.float32)); json.dump(dict(view_heights=[1, 2], z=[0, 1]), open(d + '/manifest.json', 'w')); json.dump({}, open(a[a.index('--cache_dir') + 1] + '/geometry.json', 'w'))
'''); os.chmod(f, stat.S_IRWXU)
os.environ.update(CT_WORK=T + '/w', CT_OUT=T + '/o', CT_TOOL=f); import c_run as R
n = os.cpu_count(); print('this process', os.environ.get('OMP_NUM_THREADS'), 'thread'); R.tool('x', 0, 1, [0, 4, 0, 4]); print('%.1f of %d cores were busy' % (R.tool.cores, n)); assert 'threads %d' % n in open(T + '/o/logs/tool_x.log').read(); assert R.tool.cores > .25 * n, 'the program did not use the cores'
assert os.path.exists(T + '/o/calibration/geometry.json'), 'calibration not kept'; shutil.rmtree(T); print('core test passed')
