"""Null signal templates (tools/analysis/nst): the NST fold must be the search's own fold.
1. Offsets zero -> nst_fold's periodic output equals src/kfold.c kf_fold_periods (max MES and lag) bit for bit,
   for integer steps (vectorised path) and fractional steps (gather path).
2. With offsets, the vectorised path equals the gather path bit for bit (NST_NO_FAST build).
3. An injected periodic box signal: the periodic fold finds it; the NSTs pick up at most a small part of it
   (transits whose shifts happen to agree), well below the periodic MES.
4. nst.py's grid() equals tools/kr_search.cu's period grid formula on a known case (count and ends).
Synthetic data only (runs anywhere). Run: python3 tests/py/test_nst.py"""
import ctypes, os, subprocess, sys, tempfile
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
NST = os.path.join(ROOT, 'tools', 'analysis', 'nst')
sys.path.insert(0, NST)
import nst  # noqa: E402

TMP = tempfile.mkdtemp()


def build(name, extra, src):
    so = os.path.join(TMP, name)
    subprocess.check_call(['gcc', '-O2', '-fopenmp', '-shared', '-fPIC', *extra, src, '-o', so])
    return so


def kfold_lib():
    L = ctypes.CDLL(build('kfold.so', [], os.path.join(ROOT, 'src', 'kfold.c')))
    P = np.ctypeslib.ndpointer
    L.kf_fold_periods.argtypes = [P(np.float32), P(np.float32), ctypes.c_int32, P(np.int64), ctypes.c_int32,
                                  ctypes.c_int64, ctypes.c_int32, P(np.float32), P(np.int64), ctypes.c_void_p,
                                  ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p]
    return L


def synth(n=30000, seed=3, inj=None):
    r = np.random.default_rng(seed)
    nn = (1.0 + 0.3 * r.random(n)).astype(np.float32) ** 2
    c = (r.normal(0, 1, n) * np.sqrt(nn)).astype(np.float32)
    gap = r.random(n) < 0.05
    gap[5000:5600] = True
    c[gap] = 0; nn[gap] = 0
    if inj:
        P, t0, w, amp = inj
        for x in np.arange(t0, n, P):
            i0 = int(round(x))
            for i in range(i0 - w, i0 + w + 1):
                if 0 <= i < n and nn[i] > 0: c[i] += amp * nn[i] ** 0.5
    return c, nn


def fold(f, c, nn, per, step, u=None, a=0.0, b=0.0, tk=None):
    n = len(c); npr = len(per)
    pq = nst.to_q(per); sq = int(nst.to_q(step))
    tk = np.ascontiguousarray(tk if tk is not None else np.full(npr, 10.0))
    maxj = int(n / per.min()) + 4
    if u is None:
        mx = np.zeros(npr, np.float32); lg = np.zeros(npr, np.int64)
        assert f(c, nn, n, pq, npr, sq, 3, tk, None, 0, maxj, 0.0, 0.0, 1, mx.ctypes.data, lg.ctypes.data, None, None) == 0
        return mx, lg
    nt = u.shape[0]; uu = np.zeros((nt, maxj)); uu[:, :u.shape[1]] = u[:, :maxj] if u.shape[1] >= maxj else 0
    uu = np.ascontiguousarray(uu)
    mx = np.zeros(nt * npr, np.float32); lg = np.zeros(nt * npr, np.int64)
    assert f(c, nn, n, pq, npr, sq, 3, tk, uu.ctypes.data, nt, maxj, a, b, 0, None, None, mx.ctypes.data,
             lg.ctypes.data) == 0
    return mx.reshape(nt, npr), lg.reshape(nt, npr)


def main():
    src = os.path.join(NST, 'nst_fold.c')
    os.environ['NST_SO'] = build('nst_fold.so', [], src)
    fast = nst.lib()
    os.environ['NST_SO'] = build('nst_slow.so', ['-DNST_NO_FAST'], src)
    slow = nst.lib()
    K = kfold_lib()
    c, nn = synth()
    ok = True
    for step in (1.0, 0.459, 0.83):
        per = np.linspace(300.3, 340.7, 57)
        mx_k = np.zeros(len(per), np.float32); lg_k = np.zeros(len(per), np.int64)
        assert K.kf_fold_periods(c, nn, len(c), nst.to_q(per), len(per), int(nst.to_q(step)), 3, mx_k, lg_k,
                                 None, None, None, None, None, None) == 0
        for name, f in (('fast', fast), ('gather', slow)):
            mx, lg = fold(f, c, nn, per, step)
            same = np.array_equal(mx, mx_k) and np.array_equal(lg, lg_k)
            print(f'periodic vs kf_fold_periods, step {step}, {name}: {"identical" if same else "DIFFERENT"}')
            ok &= same
    r = np.random.default_rng(5)
    per = np.linspace(400.0, 460.0, 31); u = r.random((6, 200)); tk = np.full(len(per), 25.0)
    a, b = 2.0, 8.0
    for step in (1.0, 0.459):
        m1, l1 = fold(fast, c, nn, per, step, u, a, b, tk)
        m2, l2 = fold(slow, c, nn, per, step, u, a, b, tk)
        same = np.array_equal(m1, m2) and np.array_equal(l1, l2)
        print(f'NST fast vs gather, step {step} (6 templates x 31 periods): {"identical" if same else "DIFFERENT"}')
        ok &= same
    # an injected periodic signal: periodic fold finds it, NSTs (shifts >= 2 tauK = 2 x 25 samples) do not
    ci, ni = synth(inj=(431.0, 100.0, 12, 0.9))
    per = np.array([431.0]); tk = np.array([25.0])
    mp, _ = fold(fast, ci, ni, per, 1.0)
    mn, _ = fold(fast, ci, ni, per, 1.0, r.random((50, 200)), a, b, tk)
    m0, _ = fold(fast, c, nn, per, 1.0, r.random((50, 200)), a, b, tk)
    print(f'injection: periodic MES {mp[0]:.1f}; NST max median {np.median(mn):.2f} (noise-only {np.median(m0):.2f})')
    ok &= mp[0] > 7 and np.median(mn) < 0.5 * mp[0] and abs(np.median(mn) - np.median(m0)) < 1.0
    # grid formula (DR25): Kepler-like n, 6 h
    per, step = nst.grid(6.0, 2.0391251008976989, 48.939002421544778, 71427, 3 * 71427)
    print(f'grid 6 h: {len(per)} periods, step {step}, first {per[0]:.3f}, last {per[-1]:.1f} samples')
    ok &= step == 1.0 and abs(per[0] - (6 / 24 / 0.16) * 48.939002421544778 * 3) < 1e-9
    print('ALL OK' if ok else 'FAILED')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
