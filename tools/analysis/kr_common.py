"""Shared readers and ephemeris matching for the analysis scripts (same rules as pilot_recovery.py)."""
import collections, csv, math

BKJD_TO_MJD = 2454833.0 - 2400000.5
SPAN = (54964.0, 56423.6)           # Q1-Q17, MJD
COVER, PTOL = 0.75, 0.01


def read_list(path):
    return [int(t) for t in (l.strip() for l in open(path)) if t.isdigit()]


def read_catalog(path, kind, keep=None):
    """DR25 TCE (kind 'tce') or KOI (kind 'koi') table -> {kic: [dict(P, E (MJD), dur (h), mes, name, disp)]}"""
    out = collections.defaultdict(list)
    for r in csv.DictReader(open(path)):
        k = int(r['kepid'])
        if keep is not None and k not in keep: continue
        try:
            if kind == 'tce':
                d = dict(n=int(r['tce_plnt_num']), P=float(r['tce_period']), E=float(r['tce_time0bk']) + BKJD_TO_MJD,
                         dur=float(r['tce_duration']), mes=float(r['tce_max_mult_ev']), name=f"TCE {k}-{r['tce_plnt_num']}", disp='')
            else:
                d = dict(n=0, P=float(r['koi_period']), E=float(r['koi_time0bk']) + BKJD_TO_MJD, dur=float(r['koi_duration']),
                         mes=float(r['koi_max_mult_ev'] or 'nan'), name=r['kepoi_name'], disp=r['koi_disposition'])
        except ValueError:
            continue
        out[k].append(d)
    return out


def read_results(dirs):
    """unpack_results.sh directories -> status {kic: words}, lines {kic: [split lines]} (a later dir wins)"""
    status, lines = {}, {}
    for d in dirs:
        st, ln = {}, collections.defaultdict(list)
        for line in open(f'{d}/status.txt'):
            f = line.split()
            if f: st[int(f[0])] = f[1:]
        for line in open(f'{d}/fold.txt'):
            f = line.split()
            if len(f) > 1 and f[1].isdigit(): ln[int(f[1])].append(f)
        for k in st:
            status[k] = st[k]; lines[k] = ln.get(k, [])
    return status, lines


def passes(rows, maxpass):
    """tce lines of one star -> list of dicts (det: the search acted on it; see pilot_recovery.py)"""
    t = sorted((f for f in rows if f[0] == 'tce'), key=lambda f: int(f[2]))
    out = []
    for i, f in enumerate(t):
        d = dict(ps=int(f[2]), dur=float(f[3]), mes=float(f[4]), P=float(f[5]), E=float(f[6]),
                 nev=int(f[7]) if len(f) > 7 else -1, sesmax=float(f[8]) if len(f) > 8 else math.nan,
                 mes_wo=float(f[9]) if len(f) > 9 else math.nan)
        kv = {f[j]: f[j + 1] for j in range(10, len(f) - 1, 2)} if len(f) > 10 else {}
        d['mes_unmasked'] = float(kv.get('mes_unmasked', 'nan')); d['masked_frac'] = float(kv.get('masked_frac', 'nan'))
        if 'det' in kv: d['det'] = kv['det'] == '1'
        else: d['det'] = i < len(t) - 1 or (len(t) == maxpass and d['mes'] >= 7.1)
        out.append(d)
    return out


def coverage(t, d):
    k0 = math.ceil((SPAN[0] - t['E']) / t['P']); k1 = math.floor((SPAN[1] - t['E']) / t['P'])
    if k1 < k0: return 0.0
    tol = 0.5 * (t['dur'] + d['dur']) / 24.0
    hit = 0
    for k in range(k0, k1 + 1):
        tc = t['E'] + k * t['P']
        hit += abs(tc - (d['E'] + round((tc - d['E']) / d['P']) * d['P'])) <= tol
    return hit / (k1 - k0 + 1)


def match(t, d):
    """'match' (period within 1 %, >= 75 % of t's transits covered), 'harmonic', 'period' or ''"""
    r = d['P'] / t['P']
    if abs(r - 1) <= PTOL: return 'match' if coverage(t, d) >= COVER else 'period'
    if any(abs(r / h - 1) <= PTOL for h in (1 / 3, 0.5, 2, 3)): return 'harmonic'
    return ''
