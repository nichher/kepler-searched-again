"""Synthetic check of tools/analysis/shared_glitches.py: background events at a rate that doubles halfway
(quarter-like exposure change), three planted shared glitches (one centred on a 1.5 h grid edge, one in the
sparse half), plus malformed lines. Expect all three found, no other flagged interval, rejects counted."""
import math, os, random, subprocess, sys, tempfile
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..', 'tools', 'analysis'))
import shared_glitches as sg

def main():
    # poisson_sf sanity, including k << lam (old code returned 0 there)
    assert sg.poisson_sf(2, 1000.0) == 1.0
    assert abs(sg.poisson_sf(1, 2.0) - (1 - math.exp(-2))) < 1e-9
    assert sg.poisson_sf(30, 2.0) < 1e-20
    rnd = random.Random(1)
    d = tempfile.mkdtemp()
    T0, T1 = 55000.0, 55400.0
    glitches = [55100.0 + 0.5 * 1.5 / 24 * 0, 55150.0625, 55300.3]   # 55150.0625 = 1.5 h grid edge from 55000
    for kic in range(1, 1001):
        lines = []
        for _ in range(40):
            t = rnd.uniform(T0, T1)
            if t > 55200 and rnd.random() < 0.5:   # second half: half the exposure
                continue
            lines.append(f'ses {kic} 3.00 1 {rnd.uniform(7.2, 12):.3f} {t:.5f}')
        for g in glitches:
            if rnd.random() < 0.03:                # ~30 stars per glitch, small jitter
                lines.append(f'ses {kic} 6.00 1 9.000 {g + rnd.gauss(0, 0.01):.5f}')
        if kic == 5:
            lines += ['ses 5 3.00 1 inf 55010.0', 'ses 5 3.00 1 nan 55010.0', 'ses x 3 1 9 55010', 'ses 5 3 1 9']
        open(os.path.join(d, f'{kic}.txt'), 'w').write('\n'.join(lines) + '\n')
    out = os.path.join(d, 'r')
    subprocess.run([sys.executable, os.path.join(os.path.dirname(sg.__file__), 'shared_glitches.py'), d,
                    '--out', out], check=True)
    rows = open(out + '_flagged.csv').read().splitlines()[1:]
    iv = [(float(r.split(',')[0]), float(r.split(',')[1])) for r in rows]
    found = [any(a - 0.05 <= g <= b + 0.05 for a, b in iv) for g in glitches]
    extra = [x for x in iv if not any(x[0] - 0.05 <= g <= x[1] + 0.05 for g in glitches)]
    nrej = len(open(out + '_rejected.txt').read().splitlines())
    print('found', found, 'extra', extra, 'rejected', nrej)
    assert all(found) and not extra and nrej == 4
    print('OK')

main()
