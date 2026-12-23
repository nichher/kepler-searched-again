#!/usr/bin/env python3
"""scripts/injfa_rows.py (synthetic, no network): every detection is recorded, the coverage rule uses the star's own data span,
and the CPU (injfa.yml) and GPU (vultr_inj_vm.sh) lines run the same worker."""
import csv, json, os, re, subprocess, sys, tempfile
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
AN = os.path.join(ROOT, 'tools', 'analysis')
VET = os.environ.get('VETDIR', ROOT)                        # the vetter tree whose kr_common is used
ROWS = os.path.join(ROOT, 'scripts', 'injfa_rows.py')
KIC = 1
COLS = ['kic', 'pass_', 'period_d', 'epoch_mjd', 'duration_h', 'mes', 'events', 'max_ses', 'mes_without_max', 'mes_unmasked', 'robust', 'star_has_dr25']


def go(*a):
    return subprocess.run([sys.executable, ROWS, *a], check=True, capture_output=True, text=True).stdout


def star(d, span, cand=True, status='ok'):
    os.makedirs(f'{d}/un'); os.makedirs(f'{d}/run/p_real/stars')
    open(f'{d}/spec.txt', 'w').write('2.159093 54964.079629 100 1.2 9 0.5 0.01 0.4 0.25\n')
    if span: open(f'{d}/span.txt', 'w').write(span)
    tce = ['tce 1 1 1.50 21.58 2.15835410 54964.572836 9 8.4 19.9 det 1 mes_unmasked 21.6 events_unmasked 9 masked_frac 0.0',
           'tce 1 2 5.00 8.20 11.5 54970.0 3 7.9 4.0 det 1 mes_unmasked 8.2 events_unmasked 3 masked_frac 0.1',
           'tce 1 3 5.00 6.10 7.7 54970.0 3 3.9 4.0 det 0 mes_unmasked 6.1 events_unmasked 3 masked_frac 0.1']
    open(f'{d}/un/status.txt', 'w').write(f'1 {status} x\n'); open(f'{d}/un/fold.txt', 'w').write('\n'.join(tce if status == 'ok' else []) + '\n')
    open(f'{d}/run/p_real/stars/1.txt', 'w').write('\n'.join([f'status 1 {status} files 1', 'injmes 1 0 2.159 54964.08 1.2 exp 20 exp_dur 1.5 meas 21 meas_dur 1.5'] + tce) + '\n')
    with open(f'{d}/cands.csv', 'w', newline='') as f:
        w = csv.DictWriter(f, COLS); w.writeheader()
        if cand: w.writerow(dict(zip(COLS, [1, 1, 2.1583541, 54964.572836, 1.5, 21.58, 9, 8.4, 19.9, 21.6, 1, 0])))


def rec(d):
    return json.loads(go('record', VET, '7', '1', d))


def test_all_detections_and_span():
    with tempfile.TemporaryDirectory() as t:
        a, b, c = f'{t}/a', f'{t}/b', f'{t}/c'
        star(a, '56391.70 56423.50'); star(b, None); star(c, '56391.70 56423.50', status='fail')
        assert go('match', VET, f'{a}/cands.csv', f'{a}/spec.txt', f'{a}/v.csv').strip() == '1' and os.path.exists(f'{a}/v.csv')
        assert go('match', VET, f'{b}/cands.csv', f'{b}/spec.txt', f'{b}/v.csv').strip() == '0'     # mission rule, as before
        r = rec(a)
        assert r['span'] == [56391.7, 56423.5] and [x['match'] for x in r['rows']] == ['match']
        assert [(x['pass_'], x['match'], x['match_mission'], x['robust']) for x in r['dets']] == [(1, 'match', 'period', 1), (2, '', '', 0)]
        assert (r['dets'][0]['P'], r['dets'][0]['E'], r['dets'][0]['dur'], r['dets'][0]['mes']) == (2.1583541, 54964.572836, 1.5, 21.58)
        r = rec(b); assert r['span'] is None and r['rows'] == [] and len(r['dets']) == 2 and r['dets'][0]['match'] == 'period'
        assert rec(c)['dets'] is None


def test_quarter_table_matches_vetter():
    s = open(f'{VET}/tools/analysis/kr_common.py').read()
    if 'QUARTER_DAYS' not in s: print('  (this vetter tree has no quarter table: nothing to compare)'); return
    pick = lambda x: re.findall(r"'(\d{13})': \(([\d.]+), ([\d.]+)\)", x)
    assert pick(s) == pick(open(ROWS).read()) and len(pick(s)) == 19


def test_cpu_and_gpu_lines_in_step():
    rd = lambda p: open(os.path.join(ROOT, p)).read()
    cpu, gpu = rd('.github/workflows/injfa.yml'), rd('scripts/vultr_inj_vm.sh')
    assert 'injfa_one.sh' in rd('scripts/injfa_shard.sh') and 'injfa_shard.sh' in cpu and 'bash scripts/injfa_one.sh $l' in gpu
    line = '-DFOLD_CPU -x c++ tools/kr_search.cu'; assert line in cpu and line in gpu                # one source, two builds
    ref = re.findall(r'ref: ([0-9a-f]{40})', cpu); assert ref and ref == re.findall(r'ref: ([0-9a-f]{40})', rd('.github/workflows/vultr-inj.yml'))
    for v in ('KR_FAST_MEX=1', 'KR_GAPFILL_MEX=1', 'KR_GAPFILL_MODE=c'):
        n, x = v.split('='); assert v in gpu and re.search(rf"{n}[=:] *'?\"?{x}", cpu), v
    subprocess.run(['bash', '-n', *(os.path.join(ROOT, 'scripts', f) for f in ('injfa_one.sh', 'injfa_shard.sh', 'vultr_inj_vm.sh', 'vultr_inj.sh'))], check=True)


if __name__ == '__main__':
    for k, v in list(globals().items()):
        if k.startswith('test_') and callable(v):
            v(); print('ok', k)
