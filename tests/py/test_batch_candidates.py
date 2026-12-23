#!/usr/bin/env python3
"""tools/analysis/batch_candidates.py gives the same candidate rows as pilot_report.py.

Fixture: 10 stars of a real main08 batch (fixtures/vetlive/b0000.tgz, ses lines dropped) and their DR25
TCE / KOI rows. Both tools run on it; the rows must be identical. Also: a batch with no ok star still gives
a CSV with the full header (vet_live.sh vets it and pushes a header-only result). No network, a few seconds."""
import csv, os, shutil, subprocess, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
FX = os.path.join(HERE, 'fixtures', 'vetlive')
AN = os.path.join(ROOT, 'tools', 'analysis')


def run(*cmd):
    subprocess.run(cmd, check=True, env=dict(os.environ, KR_NO_LISTING='1'), stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)


def rows(path):
    with open(path) as f:
        r = list(csv.reader(f))
    return r[0], sorted(map(tuple, r[1:]))


def main():
    t = tempfile.mkdtemp()
    try:
        os.makedirs(f'{t}/stage/pod/batches')
        shutil.copy(f'{FX}/b0000.tgz', f'{t}/stage/pod/batches/')
        run('bash', f'{AN}/unpack_results.sh', f'{t}/stage', f'{t}/un')
        with open(f'{t}/stars.txt', 'w') as f:
            f.write(''.join(l.split()[0] + '\n' for l in open(f'{t}/un/status.txt')))
        tce, koi = f'{FX}/dr25_tce.csv', f'{FX}/dr25_koi.csv'
        run(sys.executable, f'{AN}/pilot_report.py', '--stage-dir', f'{t}/stage', '--stars', f'{t}/stars.txt',
            '--tce', tce, '--koi', koi, '--expect', '', '--out', f'{t}/rep')
        run(sys.executable, f'{AN}/batch_candidates.py', f'{t}/un', '--tce', tce, '--koi', koi, '--out', f'{t}/mine.csv')
        h1, r1 = rows(f'{t}/rep/candidates.csv'); h2, r2 = rows(f'{t}/mine.csv')
        assert h1 == h2, (h1, h2)
        assert r1 == r2, f'{len(r1)} report rows vs {len(r2)} batch rows'
        nrob = sum(r[h2.index('robust')] == '1' for r in r2)
        assert len(r2) > 10 and nrob >= 4, (len(r2), nrob)
        # stars matched to a DR25 TCE/KOI drop out: the fixture has 4 such stars, and not all their passes are listed
        assert any(r[h2.index('star_has_dr25')] == '1' for r in r2)
        # empty batch: header only
        os.makedirs(f'{t}/empty'); open(f'{t}/empty/status.txt', 'w').close(); open(f'{t}/empty/fold.txt', 'w').close()
        run(sys.executable, f'{AN}/batch_candidates.py', f'{t}/empty', '--tce', tce, '--koi', koi, '--out', f'{t}/e.csv')
        assert rows(f'{t}/e.csv') == (h1, []), rows(f'{t}/e.csv')
        print(f'ok: {len(r2)} rows ({nrob} robust) identical to pilot_report.py')
    finally:
        shutil.rmtree(t)


if __name__ == '__main__':
    main()
