#!/usr/bin/env python3
"""KR_DUMP (tools/kr_search.cu) and tools/perf/compare_results.py --dump: the proof of bit-identity the printed
summaries cannot give (they print MES with 4 decimals and only each fold's extrema).
 * kr_search_cpu run twice on one synthetic star: the dumps are byte-identical, hold per-(pass, duration) hashes of the
   whole float32 MES arrays and %.9g extrema; KR_DUMP_ARRAYS=1 adds every period; KR_DUMP=<dir> writes <dir>/<kic>.dump.
 * compare_results.py: two runs whose printed result files are identical but whose dumps differ in ONE period of a
   non-winning phase (a 1-ulp MES change, below 4 decimals) are equal without --dump and different with it; missing and
   empty dumps are differences.
Needs build/kr_search_cpu (make kr_search_cpu). Run: python3 tests/py/test_kr_dump.py"""
import os, re, shutil, subprocess, sys, tempfile
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE)
import test_inj_mes_e2e as e2e  # noqa: E402

KRS = e2e.KRS
CMP = os.path.join(ROOT, 'tools', 'perf', 'compare_results.py')
KIC = 7100001


def make_dump(d):
    end = e2e.make_fits(d, KIC, 5, False)
    table = os.path.join(d, 'table.txt')
    env = {k: v for k, v in os.environ.items() if not k.startswith('KR_')}
    r = subprocess.run([sys.executable, e2e.EXPORT, d, table, str(e2e.C0), str(end), str(KIC)], env=env, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    dump = os.path.join(d, 'dump')
    e2e.stand_in_stitch(table, dump, KIC)
    return dump


def run(dump, out, **kv):
    env = {k: v for k, v in os.environ.items() if not k.startswith('KR_')}
    env.update(KR_GPU_LOCK_DIR='none', KR_PASSES='2', KR_MIN_PERIOD='2', KR_MAX_PERIOD='6', OMP_NUM_THREADS='1')
    env.update(kv)
    r = subprocess.run([KRS, dump, '1e-6'], env=env, capture_output=True, text=True, timeout=900)
    assert r.returncode == 0, r.stderr
    out_t = '\n'.join(re.sub(r'\b(whiten_s|fold_s|gpu_wait_s) [0-9.]+', r'\1 T', l) for l in r.stdout.splitlines())   # no timings
    open(out, 'w').write(out_t)
    return out_t


def test_dump_deterministic_and_full_precision():
    with tempfile.TemporaryDirectory() as d:
        dump = make_dump(d)
        o1 = run(dump, f'{d}/o1.txt', KR_DUMP=f'{d}/a.dump', KR_DUMP_ARRAYS='1')
        os.mkdir(f'{d}/dd')
        run(dump, f'{d}/o3.txt', KR_DUMP=f'{d}/dd')            # a second run, into a directory, without the arrays
        o0 = run(dump, f'{d}/o0.txt')                           # no dump: stdout unchanged by the option
        assert o1 == o0
        A = open(f'{d}/a.dump').read()
        assert os.listdir(f'{d}/dd') == [f'{KIC}.dump']
        fold = [l.split() for l in A.splitlines() if l.startswith('fold ')]
        assert fold and all(re.fullmatch(r'[0-9a-f]{16}', f[-1]) and re.fullmatch(r'[0-9a-f]{16}', f[-5]) for f in fold)
        assert {int(f[2]) for f in fold} == {1, 2}              # every pass, not only the first
        arr = [l for l in A.splitlines() if l.startswith('arr ')]
        assert len(arr) == sum(int(f[5]) for f in fold)         # one line per period
        assert any(l.startswith('tce ') for l in A.splitlines()) and A.splitlines()[-1].startswith('best ')
        # the full-precision winner is more than the 4 decimals printed
        mes9 = [f[9] for f in fold]
        assert any(len(m.split('.')[-1]) > 4 for m in mes9), mes9
        # two separate runs: identical apart from the optional arr lines (deterministic, so exact comparison is meaningful)
        B = open(f'{d}/dd/{KIC}.dump').read()
        assert [l for l in A.splitlines() if not l.startswith('arr ')] == B.splitlines()


def _results(path, text):
    os.makedirs(path)
    open(f'{path}/1.txt', 'w').write(text)


def test_compare_catches_one_ulp_in_a_non_winning_phase():
    star = ('status 1 ok download T stitch T search T cdpp1 T total T\n'
            'fold 1 1.50 1.0000 3.10000000 131.000000 0.0 10 2 0.0000 12.3\n'
            'best 1 1.50 1.0000 3.10000000 131.000000\nstar 1 ok whiten_s 1.00 fold_s 2.00\n')
    with tempfile.TemporaryDirectory() as d:
        _results(f'{d}/A', star); _results(f'{d}/B', star)       # printed MES equal ("1.0000" for 1.00003 and 1.00004)
        fold = ('fold 1 1 1.50 np 10 bi 3 mes 1.00003 min -2 period 3.1 epoch 131 nab 2 '
                'h_mx %s h_mn 00000000000000aa h_lx 00000000000000bb\n')
        for n, h in (('A', '0123456789abcdef'), ('B', '0123456789abcdee')):   # the hash of the arrays differs
            os.makedirs(f'{d}/D{n}'); open(f'{d}/D{n}/1.dump', 'w').write(fold % h + 'best 1 1.50 1.00003 3.1 131\n')
        def cmp(*extra):
            r = subprocess.run([sys.executable, CMP, f'{d}/A', f'{d}/B', 'x', *extra], capture_output=True, text=True)
            return r.returncode, r.stdout
        rc, out = cmp()
        assert rc == 0, out                                      # the printed summary cannot tell
        rc, out = cmp('--dump', f'{d}/DA', f'{d}/DB')
        assert rc == 1 and 'DUMP DIFF 1.dump' in out and '0 dumps bit-identical' in out, out
        shutil.copy(f'{d}/DA/1.dump', f'{d}/DB/1.dump')
        rc, out = cmp('--dump', f'{d}/DA', f'{d}/DB')
        assert rc == 0 and '1 dumps bit-identical' in out, out
        os.remove(f'{d}/DB/1.dump')                              # a missing dump is a difference
        rc, out = cmp('--dump', f'{d}/DA', f'{d}/DB')
        assert rc == 1 and 'only in A' in out, out
        open(f'{d}/DB/1.dump', 'w').write(''); open(f'{d}/DA/1.dump', 'w').write('')
        rc, out = cmp('--dump', f'{d}/DA', f'{d}/DB')
        assert rc == 1 and 'empty dump' in out, out


if __name__ == '__main__':
    if not os.path.exists(KRS):
        sys.exit(f'{KRS} missing: make kr_search_cpu')
    fails = 0
    for name, fn in sorted(globals().items()):
        if name.startswith('test_') and callable(fn):
            try:
                fn(); print('ok  ', name)
            except Exception as e:  # noqa: BLE001
                import traceback; traceback.print_exc(); fails += 1; print('FAIL', name, repr(e))
    sys.exit(1 if fails else 0)
