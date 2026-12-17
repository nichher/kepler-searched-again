#!/usr/bin/env python3
"""Score the TESS pairing pilot: tools/analysis/tess_deep.py results on tools/analysis/tess_pair_list.py's list.

Usage:  tess_pair_eval.py RESULTS_DIR [--list input.csv] [--out report.md]
RESULTS_DIR holds tess_deep's per-signal JSON files (and input.csv, the list with true_period_d and source).
  control  periodic known planets: TESS label (backs / rules out / can't test / mixed) against the expected SNR.
  pseudo   a known planet entered as a single transit: is the true period among the periods TESS supports
           (hit), is it among those TESS rules out (false exclusion: a failure of the method), and what share of
           the allowed periods is left open.
  single   real single-transit leads: label, share of allowed periods TESS rules out, supported period ranges."""
import argparse, csv, glob, json, os


def near(ranges, P, tol):
    return any(lo - tol <= P <= hi + tol for lo, hi in ranges)


def alias_hit(ranges, P, tol, nmax=4):
    hits = []
    for n in range(1, nmax + 1):
        for m in range(1, nmax + 1):
            if n == m:
                continue
            Pa = P * n / m
            if near(ranges, Pa, tol * n / m):
                hits.append(f'{n}/{m}')
    return hits


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('dir')
    ap.add_argument('--list')
    ap.add_argument('--out')
    a = ap.parse_args()
    lst = a.list or os.path.join(a.dir, 'input.csv')
    meta = {}
    for r in csv.DictReader(open(lst)):
        meta[(int(r['kic']), r['kind'], (r.get('name') or '').strip())] = r
    rows = []
    for p in sorted(glob.glob(os.path.join(a.dir, '*.json'))):
        try:
            j = json.load(open(p))
        except Exception:  # noqa: BLE001
            continue
        if 'kic' not in j:
            continue
        kind = j.get('kind')
        name = j.get('name', '')
        m = meta.get((int(j['kic']), kind, name)) or meta.get((int(j['kic']), kind, name.replace('_', ' '))) or {}
        if kind == 'control' and not m:
            m = next((v for (k, kd, _), v in meta.items() if k == int(j['kic']) and kd == 'control'), {})
        if kind == 'single' and name.endswith('_pseudo'):
            kind = 'pseudo'
        Ptrue = float(m.get('true_period_d') or 0) or None
        r = dict(kic=j['kic'], name=name, kind=kind, label=j.get('label'), note=j.get('note', ''),
                 tmag=j.get('tmag'), depth_ppm=j.get('depth_used_ppm'), source=m.get('source', ''),
                 true_P=Ptrue, n_sectors=j.get('n_sectors_used'))
        if kind in ('pseudo', 'single'):
            sup, exc = j.get('supported_ranges', []), j.get('excluded_ranges', [])
            r.update(frac_kep_excl=j.get('frac_kepler_excluded'), frac_tess_excl=j.get('frac_tess_excluded'),
                     frac_tess_cov=j.get('frac_tess_covered'), frac_tess_sup=j.get('frac_tess_supported'),
                     n_sup_ranges=len(sup), sup=sup[:8])
            if Ptrue:
                tmax = 60400.0  # ~2024 end of TESS data used here (MJD); n cycles from the event
                t1 = (j.get('kepler') or {}).get('t1') or 55700.0
                n = max(1.0, (tmax - t1) / Ptrue)
                tol = max(j.get('duration_h', 6) / 24 / (2 * n), 0.002)
                r['true_hit'] = near(sup, Ptrue, tol)
                r['true_excluded'] = near(exc, Ptrue, 0.0) and not r['true_hit']
                r['alias_hits'] = alias_hit(sup, Ptrue, tol)
        else:
            r.update(snr_exp=j.get('snr_exp'), log10_bf=j.get('log10_bf'), inj_rec=j.get('inj_rec'),
                     tess_depth=j.get('tess_depth_ppm'), tess_depth_err=j.get('tess_depth_err_ppm'),
                     n_cov=j.get('n_cov'))
        rows.append(r)
    L = []
    ctl = [r for r in rows if r['kind'] == 'control']
    L.append(f'## Controls: {len(ctl)} known long-period planets as periodic signals')
    from collections import Counter
    L.append('labels: ' + ', '.join(f'{k} {v}' for k, v in Counter(r['label'] for r in ctl).items()))
    sens = [r for r in ctl if (r.get('snr_exp') or 0) >= 7]
    L.append(f'expected TESS SNR >= 7: {len(sens)}; of those backs {sum(r["label"] == "backs" for r in sens)}, '
             f'rules out {sum(r["label"] == "rules out" for r in sens)}')
    L.append('| planet | KIC | Tmag | depth ppm | transits in TESS | exp. SNR | log10 BF | label |')
    L.append('|---|---|---|---|---|---|---|---|')
    for r in sorted(ctl, key=lambda r: -(r.get('snr_exp') or 0)):
        L.append(f"| {r['name']} | {r['kic']} | {r['tmag']} | {r['depth_ppm'] or 0:.0f} | {r.get('n_cov')} | "
                 f"{r.get('snr_exp')} | {r.get('log10_bf')} | {r['label']} |")
    ps = [r for r in rows if r['kind'] == 'pseudo']
    L.append(f'\n## Pseudo-singles: {len(ps)} known planets entered as one transit')
    L.append(f"true period supported by TESS: {sum(bool(r.get('true_hit')) for r in ps)}; "
             f"true period wrongly ruled out: {sum(bool(r.get('true_excluded')) for r in ps)}")
    L.append('| planet | true P (d) | Kepler excl. | TESS excl. | TESS covered | supported ranges | true P hit | aliases | wrongly excl. |')
    L.append('|---|---|---|---|---|---|---|---|---|')
    for r in sorted(ps, key=lambda r: -(r.get('frac_tess_excl') or 0)):
        L.append(f"| {r['name']} | {r['true_P']:.2f} | {r.get('frac_kep_excl') or 0:.0%} | {r.get('frac_tess_excl') or 0:.0%} | "
                 f"{r.get('frac_tess_cov') or 0:.0%} | {r.get('n_sup_ranges')} | {r.get('true_hit')} | "
                 f"{' '.join(r.get('alias_hits') or [])} | {r.get('true_excluded')} |")
    sg = [r for r in rows if r['kind'] == 'single']
    L.append(f'\n## Single-transit leads: {len(sg)}')
    L.append('| KIC | source | depth ppm | Tmag | TESS excl. | TESS covered | supported ranges (d) | label |')
    L.append('|---|---|---|---|---|---|---|---|')
    for r in sorted(sg, key=lambda r: -(r.get('frac_tess_excl') or 0)):
        L.append(f"| {r['kic']} | {r['source']} | {r['depth_ppm'] or 0:.0f} | {r['tmag']} | {r.get('frac_tess_excl') or 0:.1%} | "
                 f"{r.get('frac_tess_cov') or 0:.0%} | {r.get('sup')} | {r['label']} |")
    txt = '\n'.join(L) + '\n'
    if a.out:
        open(a.out, 'w').write(txt)
    print(txt)
    json.dump(rows, open(os.path.join(a.out and os.path.dirname(a.out) or '.', 'pair_eval.json'), 'w'), default=str, indent=1)


if __name__ == '__main__':
    main()
