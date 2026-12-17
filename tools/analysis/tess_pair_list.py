#!/usr/bin/env python3
"""Input list for the TESS pairing pilot (tools/analysis/tess_deep.py on long-period and single-transit Kepler signals).

Usage:  tess_pair_list.py --out DIR [--probe] [--n-controls 40] [--min-depth 2500]
Writes DIR/pair_list.csv with the tess_deep columns (kic, period_d, epoch_mjd, duration_h, depth_ppm, n_tr, kind, name,
pmin, pmax) plus true_period_d and source. Three groups:
  1. control     confirmed long-period KOIs (NASA Exoplanet Archive cumulative table, P >= 100 d, depth >= MIN ppm,
                 Kp <= 15.5) as periodic signals: does TESS back a known transit when it should?
  2. pseudo      the same planets entered as single transits (one Kepler epoch, no period): does the single-transit
                 period scan find TESS dips at the true period, and exclude the rest?
  3. single      our own single-transit leads plus published Kepler single transits (VizieR; read with --probe first).
--probe writes DIR/probe.txt: VizieR catalogue search results and the columns of each candidate table."""
import argparse, csv, io, math, os, sys, urllib.parse, urllib.request

BKJD_TO_MJD = 2454833.0 - 2400000.5
TAP = 'https://exoplanetarchive.ipac.caltech.edu/TAP/sync'
COLS = ['kic', 'period_d', 'epoch_mjd', 'duration_h', 'depth_ppm', 'n_tr', 'kind', 'name', 'pmin', 'pmax',
        'true_period_d', 'source']

# our own single-transit leads (candidates/README.md): kic, mid-time MJD, depth ppm, duration h, pmin d
OWN_SINGLES = [
    (10284655, 55990.74, 1150, 15.0, 434, 'ours: best single'),
    (7541738, 55481.57, 670, 15.0, 530, 'ours: marginal single'),
    (7694531, 56185.19, 340, 10.5, 292, 'ours: marginal single'),
    (5868059, 56366.9, 418, 12.5, 200, 'ours: Q16 single'),
]


def tap(query):
    u = TAP + '?' + urllib.parse.urlencode(dict(query=query, format='csv'))
    with urllib.request.urlopen(u, timeout=120) as r:
        return list(csv.DictReader(io.StringIO(r.read().decode())))


def controls(n, min_depth):
    q = ("select kepid,kepoi_name,kepler_name,koi_period,koi_time0bk,koi_duration,koi_depth,koi_kepmag "
         "from cumulative where koi_disposition='CONFIRMED' and koi_period>=100 and koi_depth>=%d "
         "and koi_kepmag<=15.5 order by koi_depth desc" % min_depth)
    rows = tap(q)
    seen, out = set(), []
    for r in rows:
        kic = int(r['kepid'])
        if kic in seen:
            continue
        seen.add(kic)
        P = float(r['koi_period']); t0 = float(r['koi_time0bk']) + BKJD_TO_MJD
        dur = float(r['koi_duration']); dep = float(r['koi_depth'])
        name = (r['kepler_name'] or r['kepoi_name']).replace(' ', '')
        n_tr = int(1470 / P) + 1
        out.append(dict(kic=kic, period_d=f'{P:.8f}', epoch_mjd=f'{t0:.6f}', duration_h=f'{dur:.3f}',
                        depth_ppm=f'{dep:.1f}', n_tr=n_tr, kind='control', name=name, pmin='', pmax='',
                        true_period_d=f'{P:.6f}', source='archive cumulative CONFIRMED'))
        # pseudo-single: the transit nearest the middle of the Kepler data (MJD ~55700)
        k = round((55700.0 - t0) / P)
        t1 = t0 + k * P
        pmin = max(30.0, 0.55 * P); pmax = min(5000.0, 2.5 * P)
        out.append(dict(kic=kic, period_d='', epoch_mjd=f'{t1:.6f}', duration_h=f'{dur:.3f}', depth_ppm=f'{dep:.1f}',
                        n_tr=1, kind='single', name=name + '_pseudo', pmin=f'{pmin:.1f}', pmax=f'{pmax:.1f}',
                        true_period_d=f'{P:.6f}', source='pseudo-single of a confirmed planet'))
        if len(seen) >= n:
            break
    return out


def own():
    return [dict(kic=k, period_d='', epoch_mjd=t, duration_h=d, depth_ppm=dep, n_tr=1, kind='single', name='single',
                 pmin=pm, pmax=5000, true_period_d='', source=s) for k, t, dep, d, pm, s in OWN_SINGLES]


def probe(path):
    from astroquery.vizier import Vizier
    lines = []
    for kw in ['Kepler single transit', 'Kepler long-period transiting planets', 'Kawahara Masuda',
               'Foreman-Mackey long-period', 'Uehara single transit', 'Planet Hunters long period Kepler',
               'Herman single transit Kepler', 'Kepler single-transit candidates']:
        try:
            cats = Vizier.find_catalogs(kw)
            for k, v in cats.items():
                lines.append(f'[{kw}] {k}: {v.description}')
        except Exception as e:  # noqa: BLE001
            lines.append(f'[{kw}] error {e}')
    ids = sorted({l.split(']')[1].split(':')[0].strip() for l in lines if '] J/' in l})
    v = Vizier(row_limit=4, columns=['**'])
    for cid in ids:
        try:
            for t in v.get_catalogs(cid):
                lines.append(f'== {cid} table {t.meta.get("name")} rows(shown) {len(t)} cols: {", ".join(t.colnames)}')
                for r in t[:3]:
                    lines.append('   ' + ' | '.join(str(r[c]) for c in t.colnames[:16]))
        except Exception as e:  # noqa: BLE001
            lines.append(f'== {cid} error {e}')
    open(path, 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', required=True)
    ap.add_argument('--probe', action='store_true')
    ap.add_argument('--n-controls', type=int, default=40)
    ap.add_argument('--min-depth', type=float, default=2500)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    if a.probe:
        probe(os.path.join(a.out, 'probe.txt'))
    rows = own() + controls(a.n_controls, a.min_depth)
    with open(os.path.join(a.out, 'pair_list.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=COLS); w.writeheader(); w.writerows(rows)
    print(f'{len(rows)} rows -> {a.out}/pair_list.csv')


if __name__ == '__main__':
    main()
