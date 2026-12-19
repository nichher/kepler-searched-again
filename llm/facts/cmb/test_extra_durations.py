#!/usr/bin/env python3
"""KR_EXTRA_DURATIONS (tools/kr_search.cu, the combined pass, scripts/combined_star.sh): one whitening for the 14 DR25
durations plus the extra ones, two output sections. Proof that each section is what a separate run prints, bit for bit:
 * section 1 (unprefixed lines) == a plain run (the dump's 14 durations): stdout and KR_DUMP byte-identical;
 * section 2 ("x " lines) == a plain run with KR_DURATIONS = the 14 + the extra durations: stdout and the .x dump
   byte-identical (timings and section 2's own "split" line aside);
 * the same with the fold reuse off (KR_SPLIT_NO_REUSE=1), so both code paths are covered;
 * a star where an extra (long) duration wins a pass (section 2's later passes then fold every duration again);
 * injections (KR_INJ_FILE injmes lines) and KR_SES_PEAKS lines are per section;
 * bad values are refused.
Synthetic stars (tests/py/test_inj_mes_e2e.py: FITS -> tools/export_tps.py -> stand-in stitch), CPU fold on a narrow
period window. Needs build/kr_search_cpu (make kr_search_cpu). Run: python3 tests/py/test_extra_durations.py"""
import os, re, subprocess, sys, tempfile
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import test_inj_mes_e2e as e2e  # noqa: E402

KRS = e2e.KRS
DR25 = '1.5,2,2.5,3,3.5,4.5,5,6,7.5,9,10.5,12,12.5,15'
EXTRA = '18,21,24,30'
TIMING = re.compile(r'\b(whiten_s|fold_s|gpu_wait_s) [0-9.]+')


def make_dump(d, kic, inject=None, inject_random=False):
    end = e2e.make_fits(d, kic, kic % 97, False)
    table = os.path.join(d, 'table.txt')
    env = {k: v for k, v in os.environ.items() if not k.startswith('KR_')}
    if inject:
        env['KR_INJECT'] = inject
    if inject_random:
        env.update(KR_INJECT_RANDOM='1', KR_INJ_MES='9,11', KR_INJ_PMIN='3', KR_INJ_PMAX='5')
    r = subprocess.run([sys.executable, e2e.EXPORT, d, table, str(e2e.C0), str(end), str(kic)], env=env,
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    dump = os.path.join(d, 'dump')
    e2e.stand_in_stitch(table, dump, kic)
    return dump, table


def run(dump, kv, thr='1e-6'):
    env = {k: v for k, v in os.environ.items() if not k.startswith('KR_')}
    env.update(KR_GPU_LOCK_DIR='none', KR_PASSES='3', KR_MIN_PERIOD='3', KR_MAX_PERIOD='5', OMP_NUM_THREADS='2',
               KR_SES_PEAKS='5')
    env.update(kv)
    return subprocess.run([KRS, dump, thr], env=env, capture_output=True, text=True, timeout=1800)


def norm(lines):
    return [TIMING.sub(r'\1 T', l) for l in lines]


def sections(stdout):
    a = [l for l in stdout.splitlines() if not l.startswith('x ')]
    b = [l[2:] for l in stdout.splitlines() if l.startswith('x ')]
    return a, b


def check_star(d, dump, inj_file=None, expect_switch=None, **win):
    """-> (folds reused by the split run, 14-duration run, 18-duration run)."""
    extra_env = {'KR_INJ_FILE': inj_file} if inj_file else {}
    extra_env.update(win)
    r14 = run(dump, dict(KR_DUMP=f'{d}/p14.dump', **extra_env))
    r18 = run(dump, dict(KR_DUMP=f'{d}/p18.dump', KR_DURATIONS=f'{DR25},{EXTRA}', **extra_env))
    assert r14.returncode == 0 and r18.returncode == 0, r14.stderr + r18.stderr
    reused = None
    for mode in ('reuse', 'noreuse'):
        kv = dict(KR_DUMP=f'{d}/{mode}.dump', KR_EXTRA_DURATIONS=EXTRA, **extra_env)
        if mode == 'noreuse':
            kv['KR_SPLIT_NO_REUSE'] = '1'
        rs = run(dump, kv)
        assert rs.returncode == 0, rs.stderr
        a, b = sections(rs.stdout)
        split = [l for l in b if l.startswith('split ')]
        assert len(split) == 1, b[-3:]
        b = [l for l in b if not l.startswith('split ')]
        assert norm(a) == norm(r14.stdout.splitlines()), f'{mode}: section 1 differs from the 14-duration run'
        assert norm(b) == norm(r18.stdout.splitlines()), f'{mode}: section 2 differs from the 18-duration run'
        assert open(f'{d}/{mode}.dump').read() == open(f'{d}/p14.dump').read(), f'{mode}: dump 1 differs'
        assert open(f'{d}/{mode}.dump.x').read() == open(f'{d}/p18.dump').read(), f'{mode}: dump 2 differs'
        n = int(split[0].split()[-1])
        if mode == 'reuse':
            reused = n
            assert n > 0, split
        else:
            assert n == 0, split
    tce14 = [l.split() for l in r14.stdout.splitlines() if l.startswith('tce ')]
    tce18 = [l.split() for l in r18.stdout.splitlines() if l.startswith('tce ')]
    assert len(tce14) == 3 and len(tce18) == 3, (tce14, tce18)   # threshold 1e-6: every pass detects
    if expect_switch is not None:   # does an extra duration win some pass of the 18-duration search?
        assert any(float(t[3]) > 15 for t in tce18) == expect_switch, tce18
    return reused, r14, r18


def test_sections_equal_separate_runs():
    with tempfile.TemporaryDirectory() as d:
        dump, _ = make_dump(d, 7200001, inject='4.1,54963.8,900,3;3.3,54963.2,700,2')   # two short planets: 14-dur winners
        reused, r14, _ = check_star(d, dump, expect_switch=False)
        assert reused == 3 * 14, reused        # every pass's 14 shared folds reused (the winners never change)
        assert any(l.startswith('ses ') for l in r14.stdout.splitlines())


def test_extra_duration_wins_a_pass():
    with tempfile.TemporaryDirectory() as d:
        dump, _ = make_dump(d, 7200002, inject='8.5,54963.5,3000,28')   # a deep 28-h transit: a long duration wins
        # 8-9 d: durations up to 0.16 x P = 32 h have trial periods
        reused, _, _ = check_star(d, dump, expect_switch=True, KR_MIN_PERIOD='8', KR_MAX_PERIOD='9')
        assert reused < 3 * 14, reused         # section 2 diverged at pass 1: its later passes folded everything


def test_injection_lines_per_section():
    with tempfile.TemporaryDirectory() as d:
        dump, table = make_dump(d, 7200003, inject_random=True)
        _, r14, r18 = check_star(d, dump, inj_file=table + '.inject')
        assert any(l.startswith('injmes ') for l in r14.stdout.splitlines())
        assert any(l.startswith('injmes ') for l in r18.stdout.splitlines())


def test_bad_values_refused():
    with tempfile.TemporaryDirectory() as d:
        dump, _ = make_dump(d, 7200004)
        for v in ('18,x', '100', '15', '18,18', ',', '0.1'):
            r = run(dump, dict(KR_EXTRA_DURATIONS=v, KR_PASSES='0'))
            assert r.returncode == 2 and 'KR_EXTRA_DURATIONS' in r.stderr, (v, r.returncode, r.stderr)
        r = run(dump, dict(KR_EXTRA_DURATIONS='18', KR_REWHITEN='1', KR_PASSES='0'))
        assert r.returncode == 2 and 'KR_REWHITEN' in r.stderr, r.stderr


if __name__ == '__main__':
    if not os.path.exists(KRS):
        sys.exit(f'{KRS} missing: make kr_search_cpu')
    fails = 0
    for name, fn in sorted(globals().items()):
        if name.startswith('test_') and callable(fn):
            try:
                fn(); print('ok  ', name, flush=True)
            except Exception as e:  # noqa: BLE001
                import traceback; traceback.print_exc(); fails += 1; print('FAIL', name, repr(e), flush=True)
    sys.exit(1 if fails else 0)
