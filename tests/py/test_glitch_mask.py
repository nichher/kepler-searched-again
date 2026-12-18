"""Synthetic test for tools/analysis/glitch_mask.py: a planted shared event is masked; random events are not."""
import csv, os, subprocess, sys, tempfile
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
TOOL = os.path.join(HERE, '..', '..', 'tools', 'analysis', 'glitch_mask.py')


def run(rows, tmp):
    p = os.path.join(tmp, 'f.csv')
    with open(p, 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['kic', 'dip_top', 'brt_top'])
        for kic, evs in rows.items():
            w.writerow([kic, ';'.join(f'{t:.3f}:{s:.1f}:0.3:0.00' for t, s in evs), ''])
    out = os.path.join(tmp, 'm')
    subprocess.run([sys.executable, '-I', TOOL, p, '--out', out], check=True, capture_output=True)
    return list(csv.DictReader(open(out + '_intervals.csv')))


def test_planted_and_null():
    rng = np.random.default_rng(1)
    rows = {k: [(rng.uniform(130, 1580), rng.uniform(6, 40)) for _ in range(5)] for k in range(1, 20001)}
    with tempfile.TemporaryDirectory() as tmp:
        assert run(rows, tmp) == [], 'random events flagged'
        for k in range(1, 41):                       # 40 stars, one event each at BKJD 800.2
            rows[k][0] = (800.2 + rng.normal(0, 0.02), 25.0)
        iv = run(rows, tmp)
        assert any(float(r['start_bkjd']) <= 800.2 <= float(r['end_bkjd']) for r in iv), iv
        assert len(iv) == 1, iv


if __name__ == '__main__':
    test_planted_and_null(); print('ok')
