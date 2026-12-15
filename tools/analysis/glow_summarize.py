#!/usr/bin/env python3
"""Merge the shard outputs of the glow full run (glow_batch.py: candidates.csv[.gz], status.txt per shard) and
summarise: stars by status, the quiet-star flag, the test failure counts, and the candidates that pass every test
at z >= --zprod (production threshold, docs/glow_search_plan.md), each matched against the known-signal lists
(data/known/all_known_signals.csv: KOIs, Q1-Q16 / DR24 / DR25 TCEs, Kirk et al. 2016 EBs).

Quiet flag (docs/glow_search_plan.md): KIC logg >= 4.0, 4,800 <= Teff <= 6,500 K, Kp <= 14.5, CROWDSAP >= 0.95
and CDPP6 at or below the median CDPP6 of the stars meeting the first four cuts.
Usage: glow_summarize.py SHARD_DIR [SHARD_DIR ...] --out-csv passes.csv [--zprod 100] [--top 20]
"""
import argparse, csv, gzip, io, math, os, sys
from collections import Counter, defaultdict

KNOWN = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data', 'known', 'all_known_signals.csv')


def num(x):
    try:
        v = float(x)
        return v if math.isfinite(v) else float('nan')
    except (TypeError, ValueError):
        return float('nan')


def open_csv(d):
    for n in ('candidates.csv.gz', 'candidates.csv'):
        p = os.path.join(d, n)
        if os.path.exists(p):
            return io.TextIOWrapper(gzip.open(p), newline='') if n.endswith('.gz') else open(p, newline='')
    return None


def known_table(path):
    by = defaultdict(list)
    with open(path) as fh:
        for r in csv.DictReader(fh):
            try:
                by[int(r['kic'])].append((r['source'], r['label'], r['disposition'], num(r['period_d'])))
            except (KeyError, ValueError):
                pass
    return by


def relation(P, Pk):
    """'P', '2P', 'P/2', '3P/2' ... when P sits within 0.5 % of a small ratio of the known period Pk."""
    if not (P > 0 and Pk > 0):
        return ''
    for n in range(1, 5):
        for d in range(1, 4):
            if abs(P / (Pk * n / d) - 1) < 0.005:
                return 'P' if (n, d) == (1, 1) else (f'{n}P' if d == 1 else f'{n}P/{d}')
    return ''


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('dirs', nargs='+'); ap.add_argument('--out-csv', required=True)
    ap.add_argument('--zprod', type=float, default=100.0); ap.add_argument('--top', type=int, default=20)
    ap.add_argument('--known', default=KNOWN)
    a = ap.parse_args(argv)
    status = {}
    for d in a.dirs:
        p = os.path.join(d, 'status.txt')
        if os.path.exists(p):
            for line in open(p):
                f = line.rstrip('\n').split(' ')
                if f and f[0].isdigit():
                    status[int(f[0])] = f   # last line wins (a re-run's retry)
    st = Counter(v[1].split(':')[0] for v in status.values())
    err = Counter(v[1] for v in status.values() if v[1].startswith('error'))
    # quiet flag
    base = {}
    for k, f in status.items():
        if len(f) < 9 or f[1] != 'ok':
            continue
        cr, cd, te, lg, kp = (num(x) for x in f[3:8])
        if lg >= 4.0 and 4800 <= te <= 6500 and kp <= 14.5 and cr >= 0.95 and cd == cd:
            base[k] = cd
    vals = sorted(base.values()); med = vals[len(vals) // 2] if vals else float('nan')
    quiet = {k for k, cd in base.items() if cd <= med}
    rows = 0; fails = Counter(); passes = []; star_pass30 = set(); star_z100 = set(); kics_rows = set()
    for d in a.dirs:
        fh = open_csv(d)
        if fh is None:
            continue
        with fh:
            for r in csv.DictReader(fh):
                rows += 1; k = int(r['kic']); kics_rows.add(k); z = num(r['z'])
                for x in (r.get('fails') or '').split():
                    fails[x] += 1
                if z >= a.zprod:
                    star_z100.add(k)
                if r.get('pass') == '1':
                    star_pass30.add(k)
                    if z >= a.zprod:
                        r['quiet'] = int(k in quiet); passes.append(r)
    known = known_table(a.known)
    for r in passes:
        k = int(r['kic']); P = num(r['period_d']); notes = []
        for src, lab, disp, Pk in known.get(k, []):
            rel = relation(P, Pk)
            tag = f'{src}:{lab}' + (f'({disp})' if disp else '') + (f'@{rel}' if rel else f'[P={Pk:.4g}]')
            notes.append(tag)
        eb = any(s == 'EB_Kirk2016' for s, *_ in known.get(k, []))
        r['known'] = ';'.join(sorted(set(notes)))[:300]
        r['known_eb'] = int(eb)
        r['known_at_P'] = int(any(relation(P, Pk) for *_, Pk in known.get(k, [])))
    passes.sort(key=lambda r: -num(r['z']))
    cols = ['kic', 'period_d', 'z', 'A_refl_ppm', 'A_beam_ppm', 'A_ellip_ppm', 'e_refl', 'e_beam', 'e_ellip',
            'eph_A_refl', 'eph_A_beam', 'eph_A_ellip', 'eph_name', 'm_ellip_mj', 'm_beam_mj', 'companion',
            'mstar', 'rstar', 'teff', 'logg', 'kepmag', 'n_q', 'coh_chi2r', 'coh_cv', 'coh_phase_deg', 'h3_ratio',
            'sub_ratio', 'prot_ls', 'quiet', 'known_eb', 'known_at_P', 'known']
    with open(a.out_csv, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction='ignore'); w.writeheader()
        for r in passes:
            w.writerow(r)
    out = sys.stdout
    print(f'stars with a status line: {len(status)}; by status: {dict(st)}', file=out)
    if err:
        print('errors (top 8): ' + '; '.join(f'{n} {e[:90]}' for e, n in err.most_common(8)), file=out)
    print(f'candidate rows: {rows} from {len(kics_rows)} stars; quiet stars: {len(quiet)} (CDPP6 median {med:.4g} ppm '
          f'of {len(base)} dwarfs passing the other cuts)', file=out)
    print(f'stars with any row z >= {a.zprod:g}: {len(star_z100)}; stars with a passing row (z >= 30): '
          f'{len(star_pass30)}; passing rows at z >= {a.zprod:g}: {len(passes)} on {len({r["kic"] for r in passes})} '
          f'stars ({sum(int(r["kic"]) in quiet for r in passes)} quiet; {sum(r["known_at_P"] for r in passes)} '
          f'at a known period; {sum(r["known_eb"] for r in passes)} Kirk EBs)', file=out)
    print('failures (rows): ' + ', '.join(f'{k} {v}' for k, v in fails.most_common()), file=out)
    print(f'\ntop {a.top} passing (z >= {a.zprod:g}):', file=out)
    print('| KIC | P (d) | z | A_refl / A_beam / A_ellip (ppm, +-) | M sin^2 i ellip / beam (MJ) | Teff / logg / Kp | quiet | known |', file=out)
    print('|---|---|---|---|---|---|---|---|', file=out)
    for r in passes[:a.top]:
        print(f"| {r['kic']} | {num(r['period_d']):.5f} | {num(r['z']):.0f} | {num(r['A_refl_ppm']):.1f} / "
              f"{num(r['A_beam_ppm']):.1f} / {num(r['A_ellip_ppm']):.1f} (+-{num(r['e_ellip']):.1f}) | "
              f"{num(r['m_ellip_mj']):.2g} / {num(r['m_beam_mj']):.2g} | {num(r['teff']):.0f} / {num(r['logg']):.2f} / "
              f"{num(r['kepmag']):.1f} | {r['quiet']} | {r['known'][:80] or '-'} |", file=out)
    return 0


if __name__ == '__main__':
    sys.exit(main())
