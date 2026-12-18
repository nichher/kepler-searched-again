"""Build the cached evaluation table for the autovet loop from the vq-hosted evaluation artifact (vq-merged).

  python3 autovet/build_cache.py ARTIFACT_DIR [--locked-dir DIR]

Writes autovet/data/cache_devval.csv.gz and autovet/data/inj_devval.csv.gz (dev + val rows only, committed) and the TEST
split to DIR (default /home/claude/autovet_locked, never committed, never read by the loop). Rows: held-out DR25 KOIs
(label CONFIRMED / FP) and the inverted-control rows (label INV; any pass is a false alarm), with every metric column of
vet_periodic's output. Candidate stars (tg_v26 / vq_targets) are not used. The split is BY STAR (KIC): a fixed seed,
stratified by what a star carries (confirmed / false positive / control only), 50 % dev, 25 % val, 25 % test.
"""
import argparse, csv, glob, gzip, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SEED = 20261218
FRAC = (0.50, 0.25, 0.25)


def read_truth():
    truth = {}
    for r in csv.DictReader(open(f'{HERE}/src_data/heldout_all.csv')):
        truth[(int(r['kic']), round(float(r['period_d']), 6))] = (r['disposition'], r['koi'])
    for r in csv.DictReader(open(f'{HERE}/src_data/label_overrides.csv')):
        for k, (d, koi) in list(truth.items()):
            if koi == r['koi']: truth[k] = (r['new_disposition'], koi)
    return truth


def assign_split(strata):
    """strata: {kic: stratum string}. Returns {kic: 'dev'|'val'|'test'}; deterministic in (SEED, the KIC set)."""
    rng = np.random.RandomState(SEED)
    out = {}
    for s in sorted(set(strata.values())):
        ks = sorted(k for k, v in strata.items() if v == s)
        rng.shuffle(ks)
        n = len(ks); a = int(round(FRAC[0] * n)); b = a + int(round(FRAC[1] * n))
        for i, k in enumerate(ks): out[k] = 'dev' if i < a else 'val' if i < b else 'test'
    return out


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('artifact'); ap.add_argument('--locked-dir', default='/home/claude/autovet_locked')
    a = ap.parse_args()
    truth = read_truth()
    ss = {r['kepoi_name']: r['koi_fpflag_ss'] for r in csv.DictReader(open(f'{HERE}/src_data/dr25_koi_fpflags.csv'))}
    ho = {}
    for f in sorted(glob.glob(f'{a.artifact}/ho_v26/s*/metrics.csv')):
        for r in csv.DictReader(open(f)): ho[(int(r['kic']), round(float(r['period_d']), 6))] = r
    fa = [r for f in sorted(glob.glob(f'{a.artifact}/fa_v26/s*/metrics.csv')) for r in csv.DictReader(open(f))]
    inj = [r for f in sorted(glob.glob(f'{a.artifact}/inj*.csv')) for r in csv.DictReader(open(f)) if r['version'] == 'v261']
    cols = list(next(iter(ho.values())).keys())
    assert set(cols) <= set(fa[0].keys()) | set(cols)
    carry = {}
    for (k, p), (d, koi) in truth.items():
        carry.setdefault(int(k), set()).add('C' if d == 'CONFIRMED' else 'F')
    strata = {k: ''.join(sorted(v)) for k, v in carry.items()}
    for r in fa: strata.setdefault(int(r['kic']), 'N')
    for r in inj: strata.setdefault(int(r['kic']), 'N')
    split = assign_split(strata)
    rows = []
    for key, r in ho.items():
        d, koi = truth[key]
        rows.append(dict(r, set='ho', label='CONFIRMED' if d == 'CONFIRMED' else 'FP', koi=koi, fp_ss=ss.get(koi, ''), split=split[key[0]]))
    for i, r in enumerate(fa):
        rows.append(dict(r, set='fa', label='INV', koi='', fp_ss='', split=split[int(r['kic'])]))
    allcols = ['set', 'label', 'koi', 'fp_ss', 'split'] + cols
    icols = ['split', 'kic', 'kind', 'outcome', 'injected_snr', 'period_d', 'depth_ppm', 'crowd_med', 'vet_fails']
    os.makedirs(a.locked_dir, exist_ok=True)
    def dump(path, rs, cs):
        with gzip.open(path, 'wt', newline='') as f:
            w = csv.DictWriter(f, cs, extrasaction='ignore'); w.writeheader(); w.writerows(rs)
    for part, path_dev, path_inj in (('devval', f'{HERE}/data/cache_devval.csv.gz', f'{HERE}/data/inj_devval.csv.gz'), ('test', f'{a.locked_dir}/cache_test.csv.gz', f'{a.locked_dir}/inj_test.csv.gz')):
        sel = (lambda s: s != 'test') if part == 'devval' else (lambda s: s == 'test')
        dump(path_dev, [r for r in rows if sel(r['split'])], allcols)
        dump(path_inj, [dict(r, split=split[int(r['kic'])]) for r in inj if sel(split[int(r['kic'])])], icols)
    import collections
    c = collections.Counter((r['split'], r['label']) for r in rows)
    for s in ('dev', 'val', 'test'):
        print(s, 'stars', sum(v == s for v in split.values()), {l: c[(s, l)] for l in ('CONFIRMED', 'FP', 'INV')},
              'inj rows', sum(split[int(r['kic'])] == s for r in inj))


if __name__ == '__main__':
    main()
