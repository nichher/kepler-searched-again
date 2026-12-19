#!/usr/bin/env python3
"""Vetter v3 prototype: measure vet_periodic metrics (where asked) and events.py features for a list of rows.

  run_rows.py ROWS.csv OUT.csv [--cache DIR] [--known data/known/all_known_signals.csv] [--shard i/n]

ROWS.csv columns: rid, kic, period_d, epoch_mjd, duration_h, transform ('' | 'invert'), need_vet (0/1), inj (0/1), rho
  inj = 1: a quiet star; a transit is planted at a random ephemeris (seeded by rid): period log-uniform 1.5-450 d, impact
  parameter uniform 0-0.9, duration from the star's mean density `rho` (solar units; 1 when empty) for a circular orbit,
  depth set so the nominal MES is log-uniform 7-40 on this star's own noise. It is then vetted at the search grid
  duration nearest the true one, with a small epoch error. period_d / epoch_mjd / duration_h of such rows are ignored.
Output: one row per input row: rid, the ephemeris used, vet_periodic's metric columns when need_vet (prefix none), the
events.py features with prefix e_, and for injections inj_* (true parameters).
"""
import argparse, csv, math, os, sys, zlib
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE)); sys.path.insert(0, HERE)
import vet_periodic as vp            # noqa: E402
from vet_events import fetch, CAD    # noqa: E402
import events as ev                  # noqa: E402

GRID_H = (1.5, 2.0, 2.5, 3.0, 3.5, 4.5, 5.0, 6.0, 7.5, 9.0, 10.5, 12.0, 12.5, 15.0)   # TPS trial durations


def draw_injection(rid, lc, rho):
    rng = np.random.default_rng(zlib.crc32(str(rid).encode()))
    t = lc['t'][np.isfinite(lc['t'])]
    P = float(np.exp(rng.uniform(math.log(1.5), math.log(450.0))))
    ep = float(t.min() + rng.uniform(0, P))
    b = float(rng.uniform(0, 0.9))
    rho = rho if rho and np.isfinite(rho) and rho > 0 else 1.0
    dur_h = 13.0 * (P / 365.25) ** (1 / 3) * rho ** (-1 / 3) * math.sqrt(1 - b * b)
    dur_h = float(np.clip(dur_h, 1.0, 20.0))
    mes = float(np.exp(rng.uniform(math.log(7.0), math.log(40.0))))
    return P, ep, b, dur_h, mes, rng


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('rows'); ap.add_argument('out'); ap.add_argument('--cache', default='lc_cache')
    ap.add_argument('--known', default=os.path.join(HERE, '..', '..', '..', 'data', 'known', 'all_known_signals.csv'))
    ap.add_argument('--shard', default='0/1'); ap.add_argument('--keep-cache', action='store_true')
    a = ap.parse_args()
    si, sn = (int(v) for v in a.shard.split('/'))
    known = {}
    if a.known and os.path.exists(a.known):
        for r in csv.DictReader(open(a.known)):
            try:
                known.setdefault(int(r['kic']), []).append((float(r['period_d']), float(r['epoch_mjd']), float(r['duration_h']) / 24))
            except (ValueError, KeyError):
                continue
    rows = [r for r in csv.DictReader(open(a.rows))]
    # shard by star so one star's files are fetched once
    kics = sorted({int(r['kic']) for r in rows})
    mine = {k for i, k in enumerate(kics) if i % sn == si}
    rows = sorted((r for r in rows if int(r['kic']) in mine), key=lambda r: int(r['kic']))
    outs = []
    cur, lc0 = None, None
    for r in rows:
        kic = int(r['kic'])
        o = dict(rid=r['rid'], kic=kic)
        try:
            if kic != cur:
                if cur is not None and not a.keep_cache:
                    import shutil; shutil.rmtree(os.path.join(a.cache, f'{cur:09d}'), ignore_errors=True)
                os.environ.pop('VET_TRANSFORM', None)
                files = fetch(kic, a.cache); lc0 = vp.load_lc(files); cur = kic
            lc = vp.transform_lc(lc0, r.get('transform') or '')
            others = known.get(kic, ()) if not r.get('transform') else ()
            if r.get('inj') == '1':
                rho = float(r['rho']) if r.get('rho') else float('nan')
                P, ep, b, dur_h, mes_t, rng = draw_injection(r['rid'], lc, rho)
                pre = ev.event_features(lc, P, ep, dur_h / 24)
                if pre.get('ev_err') or pre.get('n_ev', 0) < 3:
                    o.update(fails='setup-error', inj_note=pre.get('ev_err', 'few-events')); outs.append(o); continue
                good = (lc['q'] == 0) & np.isfinite(lc['pdc'])
                x = lc['pdc'][good]
                d1 = np.diff(x); sd = 1.4826 * np.median(np.abs(d1 - np.median(d1))) / math.sqrt(2)   # per-cadence scatter
                nin = max(1, int(round(dur_h / 24 / CAD)))
                depth = mes_t * sd * pre['ses_scale'] / math.sqrt(pre['n_ev'] * nin) / 0.8             # 0.8: mean of the limb-darkened shape
                lc = ev.inject(lc, P, ep, dur_h / 24, depth, b)
                dur_v = min(GRID_H, key=lambda g: abs(g - dur_h))
                ep_v = ep + rng.normal(0, 0.05) * dur_h / 24
                o.update(inj_period_d=P, inj_epoch_mjd=ep, inj_b=b, inj_dur_h=dur_h, inj_mes=mes_t, inj_depth_ppm=depth * 1e6,
                         inj_pre_mes=pre['mes'])
                c = dict(kic=str(kic), period_d=P, epoch_mjd=ep_v, duration_h=dur_v)
            else:
                c = dict(kic=str(kic), period_d=float(r['period_d']), epoch_mjd=float(r['epoch_mjd']), duration_h=float(r['duration_h']))
            o.update(period_d=c['period_d'], epoch_mjd=c['epoch_mjd'], duration_h=c['duration_h'])
            if r.get('need_vet') == '1' or r.get('inj') == '1':
                m, _ = vp.vet(c, None, others, _lc=lc)
                vp.verdict(m, 3, 7.0, {})
                vp.round_row(m)
                o.update({k: v for k, v in m.items() if k not in ('kic',)})
            e = ev.event_features(lc, float(c['period_d']), float(c['epoch_mjd']), float(c['duration_h']) / 24, others)
            o.update({f'e_{k}': (round(float(v), 5) if isinstance(v, (float, np.floating)) else v) for k, v in e.items()})
        except Exception as ex:   # one bad star must not stop the shard
            o['e_ev_err'] = f'error: {type(ex).__name__}: {str(ex)[:80]}'
        outs.append(o)
        if len(outs) % 25 == 0:
            print(len(outs), 'of', len(rows), file=sys.stderr, flush=True)
    keys = []
    for o in outs:
        keys += [k for k in o if k not in keys]
    with open(a.out, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=keys); w.writeheader(); w.writerows(outs)
    print(f'{len(outs)} rows -> {a.out}', file=sys.stderr)


if __name__ == '__main__':
    main()
