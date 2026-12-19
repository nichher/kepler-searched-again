#!/usr/bin/env python3
"""KR_TPS_VETO=1 (NASA's TPS veto loop in tools/kr_search.cu + src/tpsveto.c, docs/tps_veto.md) on synthetic stars.
 * off by default: no vfold/vbest lines, stdout identical to KR_TPS_VETO=0;
 * on: the first-pass fold lines are unchanged (the veto acts after the fold); one vfold line per duration and pass;
   an injected periodic planet passes the vetoes at its period (candidate 1, RS and chi-square near the MES);
 * a dominant single event that makes a periodic detection is vetoed and removed (feature removal), no detection;
 * KR_VETO_CHECK evaluates given ephemerides without the search (KR_NO_FOLD=1).
Needs build/kr_search_cpu (make kr_search_cpu). Run: python3 tests/py/test_tps_veto.py"""
import os, re, subprocess, sys, tempfile
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import test_inj_mes_e2e as e2e  # noqa: E402


def make(d, kic, mode):
    end = e2e.make_fits(d, kic, 7, True)
    table = os.path.join(d, 'table.txt')
    env = {k: v for k, v in os.environ.items() if not k.startswith('KR_')}
    if mode == 'planet':
        env.update(KR_INJECT_RANDOM='1', KR_INJ_MES='14,16', KR_INJ_PMIN='3', KR_INJ_PMAX='8')
    r = subprocess.run([sys.executable, e2e.EXPORT, d, table, str(e2e.C0), str(end), str(kic)], env=env, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    if mode == 'single':   # one 6 h dip of 4000 ppm: a dominant single event
        T = np.loadtxt(table)
        T[6000:6012, 4] *= (1 - 4e-3)
        np.savetxt(table, T)
    dump = os.path.join(d, 'dump')
    e2e.stand_in_stitch(table, dump, kic)
    return dump, table


def run(dump, pmin, pmax, **kv):
    env = {k: v for k, v in os.environ.items() if not k.startswith('KR_')}
    env.update(KR_GPU_LOCK_DIR='none', KR_PASSES='2', KR_MIN_PERIOD=str(pmin), KR_MAX_PERIOD=str(pmax), OMP_NUM_THREADS='2')
    env.update(kv)
    r = subprocess.run([e2e.KRS, dump], env=env, capture_output=True, text=True, timeout=1200)
    assert r.returncode == 0, r.stderr
    return [re.sub(r'\b(whiten_s|fold_s|gpu_wait_s|s) [0-9.]+', r'\1 T', l) for l in r.stdout.splitlines()]


def rows(out, kind):
    return [l.split() for l in out if l.startswith(kind + ' ')]


def test_planet():
    with tempfile.TemporaryDirectory() as d:
        dump, table = make(d, 7100002, 'planet')
        P = float(open(table + '.inject').read().split()[2])
        off = run(dump, 0.9 * P, 1.1 * P)
        assert run(dump, 0.9 * P, 1.1 * P, KR_TPS_VETO='0') == off
        assert not rows(off, 'vfold') and not rows(off, 'vbest')
        on = run(dump, 0.9 * P, 1.1 * P, KR_TPS_VETO='1')
        assert rows(on, 'fold') == rows(off, 'fold')                  # the veto acts after the fold
        v1 = [v for v in rows(on, 'vfold') if v[2] == '1']
        assert len(v1) == len(rows(off, 'fold'))
        t = rows(on, 'tce')[0]
        assert abs(float(t[5]) / P - 1) < 1e-3 and t[t.index('det') + 1] == '1' and t[t.index('veto') + 1] == '1', t
        mes, rs, chi2 = float(t[4]), float(t[t.index('rs') + 1]), float(t[t.index('chi2') + 1])
        assert rs > 6.8 and chi2 > 7.0 and rs > 0.6 * mes, t
        assert rows(on, 'vbest') and abs(float(rows(on, 'vbest')[0][4]) / P - 1) < 1e-3
        # KR_VETO_CHECK at the injected ephemeris, no search
        inj = open(table + '.inject').read().split()
        open(f'{d}/chk.txt', 'w').write(f'0 {inj[2]} {inj[3]} inj\n{float(inj[5]):.2f} {float(inj[2]) * 1.37} {inj[3]} wrongP\n')
        ck = rows(run(dump, 0.9 * P, 1.1 * P, KR_VETO_CHECK=f'{d}/chk.txt', KR_NO_FOLD='1'), 'vcheck')
        assert len(ck) == 2 and ck[0][2] == 'inj' and ck[0][ck[0].index('pass') + 1] == '1', ck
        assert ck[1][ck[1].index('pass') + 1] == '0', ck


def test_single_event_vetoed():
    with tempfile.TemporaryDirectory() as d:
        dump, _ = make(d, 7100003, 'single')
        off = run(dump, 8, 12)
        t = rows(off, 'tce')[0]
        assert t[t.index('det') + 1] == '1' and float(t[8]) > 20, t   # without the veto: a detection made by one event
        on = run(dump, 8, 12, KR_TPS_VETO='1')
        v = [x for x in rows(on, 'vfold') if x[2] == '1']
        assert all(x[7] == '0' for x in v), v                          # no duration passes
        assert any(int(x[x.index('removed') + 1]) >= 1 for x in v)     # the event was removed (feature removal)
        t = rows(on, 'tce')[0]
        assert t[t.index('det') + 1] == '0' and t[t.index('veto') + 1] == '0', t
        assert not rows(on, 'vbest')


if __name__ == '__main__':
    test_planet(); test_single_event_vetoed(); print('test_tps_veto: ok')
