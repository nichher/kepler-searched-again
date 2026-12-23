"""Shared readers and ephemeris matching for the analysis scripts (same rules as pilot_recovery.py)."""
import collections, csv, math, os, sys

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


# file-name stamp of a Kepler long-cadence quarter -> first and last day with data (BKJD)
QUARTER_DAYS = {'2009131105131': (120.5, 130.3), '2009166043257': (131.5, 165.0), '2009259160929': (169.8, 258.5),
                '2009350155506': (260.2, 349.5), '2010009091648': (352.4, 372.0), '2010078095331': (352.4, 442.2),
                '2010174085026': (443.5, 538.2), '2010265121752': (539.5, 629.3), '2010355172524': (630.2, 719.5),
                '2011073133259': (735.4, 802.3), '2011177032512': (808.5, 905.9), '2011271113734': (906.8, 1000.3),
                '2012004120508': (1001.2, 1098.3), '2012088054726': (1099.4, 1182.0), '2012179063303': (1182.8, 1273.1),
                '2012277125453': (1274.1, 1371.3), '2013011073258': (1373.5, 1471.1), '2013098041711': (1472.1, 1558.0),
                '2013131215648': (1559.2, 1591.0)}


def star_span(names):
    """first and last day (MJD) with data of a star, from its kplr*-STAMP_llc.fits file names; None if none is known"""
    q = [QUARTER_DAYS[s] for s in QUARTER_DAYS if any(s in str(n) for n in names)]
    return (min(a for a, _ in q) + BKJD_TO_MJD, max(b for _, b in q) + BKJD_TO_MJD) if q else None


def lazy_span(kic, names=None):
    """callable for match(span=...): the star's data span, read once and only when a period agrees. names: function kic -> file
    names (default: the archive's file list). If the list cannot be read: a warning and the whole mission, as before v2.6.5"""
    memo = []
    def get():
        if not memo:
            try:
                if names is None:
                    if os.environ.get('KR_NO_LISTING') == '1': raise OSError('KR_NO_LISTING=1')   # tests, offline use
                    from vet_events import list_files
                    memo.append(star_span(list_files(kic)))
                else:
                    memo.append(star_span(names(kic)))
            except Exception as ex:
                print(f'WARNING: no file list for a star ({type(ex).__name__}): coverage over the whole mission', file=sys.stderr)
                memo.append(None)
        return memo[0]
    return get


def coverage(t, d, span=None):
    """share of t's transits within span that d covers. span: (first, last) MJD with data of THIS star (star_span); default the
    whole mission, which marks a correct detection on a star with few quarters as wrong (a small period error adds up)"""
    s0, s1 = SPAN if span is None else span
    k0 = math.ceil((s0 - t['E']) / t['P']); k1 = math.floor((s1 - t['E']) / t['P'])
    if k1 < k0: return 0.0
    tol = 0.5 * (t['dur'] + d['dur']) / 24.0
    hit = 0
    for k in range(k0, k1 + 1):
        tc = t['E'] + k * t['P']
        hit += abs(tc - (d['E'] + round((tc - d['E']) / d['P']) * d['P'])) <= tol
    return hit / (k1 - k0 + 1)


def match(t, d, span=None):
    """'match' (period within 1 %, >= 75 % of t's transits covered), 'harmonic', 'period' or ''.
    span: (first, last) MJD with data of the star, or a function giving it (lazy_span, star_span); None = whole mission"""
    r = d['P'] / t['P']
    if callable(span) and abs(r - 1) <= PTOL: span = span()
    if abs(r - 1) <= PTOL: return 'match' if coverage(t, d, span) >= COVER else 'period'
    if any(abs(r / h - 1) <= PTOL for h in (1 / 3, 0.5, 2, 3)): return 'harmonic'
    return ''
