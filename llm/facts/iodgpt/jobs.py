"""Frames in parallel: every job fetches one raw frame (unless it is there already) and extracts it. Downloads queue behind one lock for the whole machine
(iodc/archive.py), so more jobs never mean more load on the archive. The number of jobs is cut to what the memory allows."""
import os, signal
from concurrent.futures import ProcessPoolExecutor
from concurrent.futures.process import BrokenProcessPool

GB_JOB, GB_MAIN = 0.45, 0.6      # memory of one job (measured peak 0.33 GB, scripts/v3/memory.py) and of the main program
_pool = None


def free_gb():
    """Memory that programs can still use."""
    try: return next(int(l.split()[1]) for l in open('/proc/meminfo') if l.startswith('MemAvailable')) / 1048576
    except (OSError, StopIteration): return os.sysconf('SC_PAGE_SIZE') * os.sysconf('SC_PHYS_PAGES') / 2 ** 30 * 0.5      # macOS


def allowed(jobs, memory_gb=None):
    """Jobs that fit into memory_gb (default: 70% of the free memory), at least 1."""
    return max(1, min(jobs, int(((memory_gb or 0.7 * free_gb()) - GB_MAIN) / GB_JOB)))


def _start():
    os.environ.update(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')      # before numpy is loaded: one core per job
    signal.signal(signal.SIGINT, signal.SIG_IGN)      # Ctrl-C is handled by the main program
    try: import ctypes; ctypes.CDLL(None).prctl(1, signal.SIGTERM)      # Linux: end when the main program dies
    except (OSError, AttributeError): pass


def pool(n):
    """The pool of n jobs, kept for the whole run."""
    global _pool
    import multiprocessing as mp
    if _pool is None or _pool[0] != n:
        close(); _pool = n, ProcessPoolExecutor(n, mp.get_context('spawn'), _start)
    return _pool[1]


def close():
    global _pool
    if _pool: _pool[1].shutdown(wait=True, cancel_futures=True); _pool = None


_seen = {}


def _load(path):
    """The last flat and the iodine reference stay in memory."""
    import numpy as np
    if path not in _seen:
        if path.endswith('.npy'): [_seen.pop(k) for k in list(_seen) if k.endswith('.npy')]; _seen[path] = np.load(path).astype(float)
        else: z = np.load(path); _seen[path] = z['wave'], z['flux']
    return _seen[path]


def _one(row, flat, raw, star, atlas, like, activity, whole=True):
    from . import nights
    return nights.attempt(row, _load(flat), raw, star, _load(atlas) if atlas else None, like, activity, whole)


def frames(tasks, n, ahead=None):
    """Results of _one(*task) in the order of the tasks. At most `ahead` tasks are under way or waiting to be read."""
    if n <= 1:
        for t in tasks: yield _one(*t)
        return
    from collections import deque
    p = pool(n); q = deque(); it = iter(tasks); ahead = ahead or 2 * n + 2
    try:
        while True:
            while len(q) < ahead:
                t = next(it, None)
                if t is None: break
                q.append(p.submit(_one, *t))
            if not q: return
            yield q.popleft().result()
    except BrokenProcessPool as e: close(); raise RuntimeError('a job was ended by the system, most likely for lack of memory. Give the same command again, with fewer --jobs or a lower --memory') from e
    finally: [f.cancel() for f in q]
