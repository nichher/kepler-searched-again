"""weird_score v2: glitch-mask removal, data-quantity correction, no saturated ties (synthetic sample)."""
import csv, os, subprocess, sys, tempfile, random
HERE = os.path.dirname(os.path.abspath(__file__))
SCORE = os.path.join(HERE, '..', '..', 'tools', 'analysis', 'weird_score.py')
COLS = ('kic,n_good,noise_ppm,amp,amp_snr,skew,tail,vn,per_frac,per_p,fold_skew,res_amp,res_skew,n_dip,dip_max,dip_dur,dip_cv,'
        'dip_aper,dip_top,dip_rb,dip_edge,dip_sap,n_brt,brt_max,brt_dur,brt_cv,brt_aper,brt_top,brt_rb,brt_edge,brt_sap,slow_brt,'
        'slow_dip,slow_sap,q_ramp,q_ramp_snr,nonstat,season,status').split(',')

def make(d, n=4000):
    rng = random.Random(1)
    rows = []
    for i in range(n):
        short = i % 8 == 0
        ng = rng.randint(3000, 15000) if short else rng.randint(55000, 62000)
        sc = 2.0 if short else 1.0          # short data sets: heavier tails, as in the real run
        r = {c: f'{abs(rng.gauss(0, sc)):.4f}' for c in COLS}
        r.update(kic=str(1000000 + i), n_good=str(ng), noise_ppm='100', per_frac=f'{abs(rng.gauss(0, .1)):.3f}', per_p='0.5',
                 n_dip='0', dip_top='', n_brt='0', brt_top='', dip_aper='0', brt_aper='0', dip_max='0', brt_max='0', dip_dur='0', brt_dur='0', dip_cv='0', brt_cv='0',
                 dip_rb='0', brt_rb='0', dip_edge='0', brt_edge='0', dip_sap='1', brt_sap='1', status='ok', season='1', q_ramp='1')
        rows.append(r)
    # star 0: one huge brightening inside a masked interval only -> its brt_max must fall back
    rows[1].update(n_brt='1', brt_max='3.0', brt_dur='0.2', brt_top='500.10:1000.0:0.20:0.00', n_good='60000')
    with open(os.path.join(d, 'f.csv'), 'w', newline='') as fo:
        w = csv.DictWriter(fo, fieldnames=COLS); w.writeheader(); w.writerows(rows)
    open(os.path.join(d, 'mask.csv'), 'w').write('start_bkjd,end_bkjd,n_stars\n500.0,500.5,40\n')
    open(os.path.join(d, 'koi.csv'), 'w').write('kepid,koi_disposition\n')
    open(os.path.join(d, 'tce.csv'), 'w').write('kepid\n')
    open(os.path.join(d, 'known.csv'), 'w').write('kic,class,name,note\n')

def test_v2():
    d = tempfile.mkdtemp()
    make(d)
    out = os.path.join(d, 'r.csv')
    subprocess.run([sys.executable, SCORE, os.path.join(d, 'f.csv'), '--koi', os.path.join(d, 'koi.csv'), '--tce', os.path.join(d, 'tce.csv'),
                    '--known', os.path.join(d, 'known.csv'), '--mask', os.path.join(d, 'mask.csv'), '--minbin', '300', '--out', out],
                   check=True, capture_output=True)
    r = list(csv.DictReader(open(out)))
    rank = {x['kic']: int(x['rank']) for x in r}
    m = [x for x in r if x['kic'] == '1000001'][0]
    assert float(m['masked_frac']) == 1.0 and m['category'].startswith('glitch?_masked'), m
    assert rank['1000001'] > 400, rank['1000001']            # masked event no longer makes it weird
    top = r[:200]
    short = sum(int(x['n_good']) < 20000 for x in top) / len(top)
    assert short < 0.25, short                                # 12.5% of the sample is short; old scoring put most at the top
    w = [x['weirdness'] for x in r[:50]]
    assert len(set(w)) > 40                                   # no saturated block of ties at the top


def test_cap_is_independent_of_bin_size():
    """A unique maximum scores the same in a 1,500-star and a 3,000-star bin (v2.2 scored it ~0.25 higher in the bigger one)."""
    import numpy as np
    sys.path.insert(0, os.path.dirname(SCORE))
    from weird_score import normal_score, tail_excess
    rng = np.random.default_rng(5)
    M = 1500; eps = 1.0 / (M + 1)
    small = np.sort(rng.normal(size=1500)); big = np.sort(rng.normal(size=3000))
    for x in (np.array([50.0]), np.array([small[-1]])):          # a star beyond every reference value, and the reference maximum
        zs = normal_score(small, x, eps)[0]
        zb = normal_score(big, x if x[0] > 10 else np.array([big[-1]]), eps)[0]
        assert abs(zs - zb) < 1e-12, (zs, zb)
    zlow = normal_score(small, np.array([-50.0]), eps)[0]
    assert abs(zlow + normal_score(big, np.array([50.0]), eps)[0]) < 1e-12   # symmetric
    # below the cap Z is the plain rank percentile: the second-from-top of 3,000 is lower than the top
    assert normal_score(big, np.array([big[-2]]), eps)[0] <= normal_score(big, np.array([big[-1]]), eps)[0]
    # stars tied at the cap keep their order through the tie-breaker
    assert tail_excess(big, np.array([60.0]))[0] > tail_excess(big, np.array([20.0]))[0] > 0 == tail_excess(big, np.array([0.0]))[0]
