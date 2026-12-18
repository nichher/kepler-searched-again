"""export_tps.py KR_GLITCH_MASK (+ KR_GLITCH_MID_ONLY / KR_GLITCH_MIN_STARS) and KR_INJ_DUR, on synthetic quarters."""
import csv, os, subprocess, sys, tempfile
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import test_inj_mes_e2e as E  # noqa: E402


def export(d, name, **extra):
    table = os.path.join(d, name)
    env = {k: v for k, v in os.environ.items() if not k.startswith('KR_')}
    env.update(extra)
    r = subprocess.run([sys.executable, E.EXPORT, d, table, str(E.C0), str(E.C0 + E.NQ * (E.QLEN + 60) - 61), '777'],
                       env=env, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return table, r.stdout


with tempfile.TemporaryDirectory() as d:
    E.make_fits(d, 777, 1, False)
    base, _ = export(d, 'base.txt')
    T0 = np.loadtxt(base)
    mid = T0[:, 2] - E.BKJD2MJD
    a, b = 140.0, 142.0                                   # inside quarter 1 data
    m = os.path.join(d, 'mask.csv')
    with open(m, 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['start_bkjd', 'end_bkjd', 'n_stars', 'near_gap'])
        w.writerow([a, b, 50, 0])                          # mid-data, weak
        w.writerow([200.0, 201.0, 500, 1])                 # near a gap, strong
    inw = lambda lo, hi: (mid >= lo) & (mid <= hi)         # noqa: E731
    for kw, want in (({}, inw(a, b) | inw(200.0, 201.0)),
                     ({'KR_GLITCH_MID_ONLY': '1'}, inw(a, b)),
                     ({'KR_GLITCH_MIN_STARS': '100'}, inw(200.0, 201.0)),
                     ({'KR_GLITCH_MID_ONLY': '1', 'KR_GLITCH_MIN_STARS': '100'}, np.zeros(len(mid), bool))):
        t, out = export(d, 'mask.txt', KR_GLITCH_MASK=m, **kw)
        T = np.loadtxt(t)
        gap0, gap1 = T0[:, 6] != 0, T[:, 6] != 0
        assert np.array_equal(gap1, gap0 | want), kw
        assert (T[gap1, 4] == 0).all() and (T[~gap0 & ~want, 4] == T0[~gap0 & ~want, 4]).all(), kw
    assert (T0[:, 6] != 0).sum() == (np.loadtxt(export(d, 'x.txt')[0])[:, 6] != 0).sum()
    # KR_INJ_DUR: duration inside the range, other draws unchanged
    t1, _ = export(d, 'i1.txt', KR_INJECT_RANDOM='1', KR_INJ_PMIN='40', KR_INJ_PMAX='400')
    t2, _ = export(d, 'i2.txt', KR_INJECT_RANDOM='1', KR_INJ_PMIN='40', KR_INJ_PMAX='400', KR_INJ_DUR='18,36')
    s1, s2 = open(t1 + '.inject').read().split(), open(t2 + '.inject').read().split()
    assert s1[2] == s2[2] and s1[3] == s2[3], (s1, s2)    # same period and epoch
    assert 18 <= float(s2[5]) <= 36 and float(s1[5]) < 14, (s1, s2)
print('ok')
