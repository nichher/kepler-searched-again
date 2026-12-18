#!/usr/bin/env python3
"""Summarise a KBonus pilot run (docs/background_stars.md).

Usage: pilot_summary.py LIST RESULTS_DIR [--invert DIR] [--known data/known/all_known_signals.csv]
                        [--betka compact-signals.csv.gz] [--targets LIST[,LIST...]] [--out candidates.csv] [--min-mes 7.1]

RESULTS_DIR (and --invert) hold stars/<pid>.txt from scripts/kbonus_star.sh.
For every detection the search acted on (det 1) with MES >= --min-mes:
  leak     the period (or 1/2, 2x, 1/3, 3x, 1/4, 4x) matches within 0.3 % a known signal (KOI, TCE, Kirk EB) of the
           source itself (when its KBonus file is named by a KIC ID: leak_match then reads 'self'), of the
           stamp's own target or of the KOI host the source neighbours, AND the epochs agree within
           max(2 durations, 0.1 d) after folding: a known signal, or the target's signal leaking into the source
  target   the source's own KIC ID is in a --targets list (a DR25 target the main run searches directly)
  betka    the source has a Betka v1 signal at the same period (0.3 %, harmonics as above)
  new      neither
Inverted runs give the false-alarm count at the same threshold (the control).
"""
import sys, argparse, bisect, collections, csv, glob, gzip, math, os, re

BKJD_TO_MJD = 54832.5
HARM = (1, 2, 0.5, 3, 1 / 3, 4, 0.25)   # 4P and P/4 too (KOI-5513 found at P/4, KOI-2475 at 4P; 2026-12-16)

ap = argparse.ArgumentParser()
ap.add_argument('list'); ap.add_argument('res')
ap.add_argument('--invert'); ap.add_argument('--known', default='data/known/all_known_signals.csv')
ap.add_argument('--betka'); ap.add_argument('--out', default='kbonus_pilot_candidates.csv')
ap.add_argument('--min-mes', type=float, default=7.1)
ap.add_argument('--chance-coinc', action='store_true',
                help='systematic only when the coincidence count is unlikely by chance (p < 1e-3, exact Poisson-binomial '
                     'null: each other source in the period window matches the epoch with p = 1 - (1 - min(1, 1 d / P))^k, '
                     'k its detections in the window), or the detection sits in a period pile-up (a log-period bin over '
                     '0.5-30 d > 3x its 31-bin running median, reflected at the edges, and >= 20 detections). For runs of '
                     'tens of thousands of sources, where >= 2 chance coincidences are the norm (full run 2026-12-17)')
ap.add_argument('--targets', default='', help='comma-separated files of KIC IDs the main run searches (first column)')
a = ap.parse_args()

src = {}
for line in open(a.list):
    if line.startswith('#'): continue
    f = line.split()
    m = re.search(r'_kic-(\d+)_', f[2])   # KBonus names a source's file by its own KIC ID when it has one
    src[int(f[0])] = dict(pid=int(f[0]), gaia=f[1], G=float(f[3]), role=f[4], tpf=int(f[5]), nn=int(f[6]),
                          nn_dist=float(f[7]), psffrac=float(f[8]), own=int(m.group(1)) if m else 0)

targets = set()
for fn in filter(None, a.targets.split(',')):
    for line in open(fn):
        f = line.split()
        if f and f[0].isdigit(): targets.add(int(f[0]))

known = collections.defaultdict(list)
n_bad_epoch = 0


def num(x):
    """float, or nan for blank / whitespace / NA / any other unparseable marker (DeepSeek review 2026-12-17: a bad
    duration or epoch used to drop the whole known signal)"""
    try: return float(x)
    except (TypeError, ValueError): return float('nan')


for r in csv.DictReader(open(a.known)):
    try: kic, P = int(r['kic']), float(r['period_d'])
    except (TypeError, ValueError): continue   # only an unusable KIC or period drops a known signal
    e = num(r['epoch_bkjd'])
    # epoch sanity (MAI-2 review 2026-12-17: the known list had EB epochs down to -49345 "BKJD" and a table whose BJD
    # mid-times were never converted). Full BJD and MJD are converted. A reference epoch does not have to fall inside
    # the mission (pre-launch ground or post-mission follow-up mid-times fold onto Kepler events just as well; DeepSeek
    # + Gemini review 2026-12-17), so only epochs outside BKJD -3000..6000 (1999-2025) are treated as unknown and
    # match on period alone (see leak_match)
    if e > 2.4e6: e -= 2454833.0
    elif 40000.0 < e < 80000.0: e -= BKJD_TO_MJD
    if not -3000.0 <= e <= 6000.0:
        if math.isfinite(e) or r['epoch_bkjd'].strip(): n_bad_epoch += 1
        e = float('nan')
    known[kic].append((P, e + BKJD_TO_MJD, num(r['duration_h']), r['label'], r['source'], r['disposition']))
if n_bad_epoch: print(f'known signals with an unusable epoch (matched on period alone): {n_bad_epoch}', file=sys.stderr)

betka = collections.defaultdict(list)
if a.betka:
    op = gzip.open if a.betka.endswith('.gz') else open
    with op(a.betka, 'rt') as fh:
        for r in csv.DictReader(fh):
            try: betka[r['source_id']].append((float(r['period_days']), r['disposition'], r['signal_id']))
            except ValueError: pass


def pmatch(p, q):
    return any(abs(p * h / q - 1) < 0.003 for h in HARM)


def leak_match(d, kics):
    for k in kics:
        cand = [m for m in known.get(k, ()) if pmatch(d['P'], m[0])]
        for (P, E, dur, lab, srcn, disp) in cand:
            if not math.isfinite(E): continue
            tol = max(2 * (d['dur'] if math.isfinite(d['dur']) else 0) / 24, 0.1)
            # epochs must agree modulo the SHORTER of the two periods: for an alias (2x, 0.5x, 3x, ...) every event of
            # the longer-period signal falls on an event of the shorter one (review 2026-12-16: harmonics used to be
            # accepted on period alone, so any signal at 2x a neighbour KOI's period was called leakage unvetted)
            base = min(d['P'], P)
            ph = ((d['E'] - E) / base) % 1.0
            if min(ph, 1 - ph) * base < tol:
                return f'{lab}:{srcn}:{disp}:kic{k}' + (':self' if k == kics[0] and k else '')
        # epoch unusable: period (or harmonic) match alone counts, tagged; only after every usable epoch of this KIC
        # failed (Gemini review 2026-12-17: an epoch-unknown row listed first used to hide an exact match)
        for (P, E, dur, lab, srcn, disp) in cand:
            if not math.isfinite(E):
                return f'{lab}:{srcn}:{disp}:kic{k}:epoch-unknown' + (':self' if k == kics[0] and k else '')
    return ''


def period_only_match(d, kics):
    """Known signals whose period (or 2x, 1/2, 3x, 1/3, 4x, 1/4) matches whatever the epoch says: an annotation for
    rows that leak_match left unmatched, so a 'new' row at a known period is never claimed without a look (the known
    list's epochs and durations are not all reliable; Kirk EB durations default to 8 h and secondaries are not listed,
    so an EB secondary sits at the EB's period with a different epoch)."""
    out = []
    for k in kics:
        for (P, E, dur, lab, srcn, disp) in known.get(k, ()):
            if pmatch(d['P'], P): out.append(f'{lab}:{srcn}:{disp}:kic{k}')
    return ';'.join(sorted(set(out)))


def read(d):
    st, det = {}, collections.defaultdict(list)
    for fn in glob.glob(f'{d}/stars/*.txt'):
        pid = int(os.path.basename(fn)[:-4])
        for line in open(fn):
            f = line.split()
            if not f: continue
            if f[0] == 'status': st[pid] = f[2]
            elif f[0] == 'tce':
                kv = {f[j]: f[j + 1] for j in range(10, len(f) - 1, 2)}
                if kv.get('det') == '1' and float(f[4]) >= a.min_mes:
                    det[pid].append(dict(ps=int(f[2]), dur=float(f[3]), mes=float(f[4]), P=float(f[5]), E=float(f[6]),
                                         nev=int(f[7])))
    return st, det


st, det = read(a.res)
rows = []
leaks_by_pid = collections.defaultdict(list)   # earlier leak rows per source (was a scan of all rows: O(n^2))
for pid, ds in det.items():
    s = src[pid]
    for d in sorted(ds, key=lambda d: d['ps']):
        # the source's own KIC first (review 2026-12-16: 900488157 = KIC 9279669 = KOI-585.01 was called new because
        # only the stamp target and the neighbour KOI were checked)
        lk = leak_match(d, [s['own']] + [s['tpf']] + ([s['nn']] if s['nn'] else []))
        bk = [x for x in betka.get(s['gaia'], ()) if pmatch(d['P'], x[0])]
        if not lk:   # a later pass re-finding an earlier pass's leaked signal (deep eclipses survive 1.5x masking)
            for r0 in leaks_by_pid[pid]:
                if pmatch(d['P'], r0['period_d']):
                    base = min(d['P'], r0['period_d']); ph = ((d['E'] - r0['epoch_mjd']) / base) % 1.0
                    tol = max(2 * (d['dur'] if math.isfinite(d['dur']) else 0) / 24, 0.1)
                    if min(ph, 1 - ph) * base < tol:   # same events as the earlier leak, not just a period alias
                        lk = 'repeat:' + r0['leak']; break
        cls = 'leak' if lk else ('betka' if bk else ('target' if s['own'] in targets else 'new'))
        rows.append(dict(pid=pid, own=s['own'], gaia=s['gaia'], G=s['G'], role=s['role'], tpf=s['tpf'], nn=s['nn'], psffrac=s['psffrac'],
                         pass_=d['ps'], mes=d['mes'], period_d=d['P'], epoch_mjd=d['E'], duration_h=d['dur'], nev=d['nev'],
                         cls=cls, leak=lk, betka=';'.join(f'{x[2]}:{x[1]}' for x in bk),
                         ponly='' if lk else period_only_match(d, [s['own']] + [s['tpf']] + ([s['nn']] if s['nn'] else []))))
        if cls == 'leak': leaks_by_pid[pid].append(rows[-1])
# systematics: the same period (0.5 %) and epoch (0.5 d) on >= 2 other sources (a planet is on one star)
def _same(a, b):
    if abs(a['period_d'] / b['period_d'] - 1) > 0.005: return False
    dd = (a['epoch_mjd'] - b['epoch_mjd']) % a['period_d']
    return min(dd, a['period_d'] - dd) < 0.5
# rows sorted by period; _same(r, o) needs o's period within [P / 1.005, P / 0.995] (a window search, not O(n^2))
_byP = sorted(rows, key=lambda o: o['period_d']); _Ps = [o['period_d'] for o in _byP]
for r in rows:
    lo = bisect.bisect_left(_Ps, r['period_d'] / 1.0051); hi = bisect.bisect_right(_Ps, r['period_d'] / 0.9949)
    r['coinc'] = len({o['pid'] for o in _byP[lo:hi] if o['pid'] != r['pid'] and _same(r, o)})   # distinct other sources
    r['coinc_exp'] = ''; r['pileup'] = ''
    if r['cls'] == 'new' and r['coinc'] >= 2 and not a.chance_coinc: r['cls'] = 'systematic'
if a.chance_coinc and rows:
    # Chance null, analytic (DeepSeek review 2026-12-17: a mean of 3 shuffled counts was too noisy for a 1e-3 tail).
    # For row r, every other source with a detection in r's period window matches r's epoch by chance with
    # p = 1 - (1 - q)^k, q = min(1, 1 d / P_r) (epochs within +-0.5 d modulo P_r) and k its rows in the window;
    # the count of matching sources is Poisson-binomial; its exact tail is _pb_sf below.
    import numpy as np
    from scipy.stats import binom

    def _pb_sf(c, groups, q):
        # P(X >= c) for X = sum of independent Bernoulli(1 - (1 - q)^k), m_k sources with k detections in the window:
        # exact Poisson-binomial, as a convolution of Binomial(m_k, p_k) truncated at c - 1 (DeepSeek review 2026-12-17:
        # Binomial(n, mean p) is only an approximation when k varies)
        dist = np.zeros(c); dist[0] = 1.0
        for k, m in groups.items():
            pk = binom.pmf(np.arange(c), m, 1 - (1 - q) ** k)
            dist = np.convolve(dist, pk)[:c]
        return max(0.0, 1.0 - float(dist.sum()))

    for r in rows:
        lo = bisect.bisect_left(_Ps, r['period_d'] / 1.0051); hi = bisect.bisect_right(_Ps, r['period_d'] / 0.9949)
        k = collections.Counter(o['pid'] for o in _byP[lo:hi]
                                if o['pid'] != r['pid'] and abs(r['period_d'] / o['period_d'] - 1) <= 0.005)
        q = min(1.0, 1.0 / r['period_d'])
        ps = [1 - (1 - q) ** m for m in k.values()]
        r['coinc_exp'] = round(sum(ps), 3)
        r['_chance'] = r['coinc'] >= 2 and bool(ps) and _pb_sf(r['coinc'], collections.Counter(k.values()), q) < 1e-3
    # period pile-up: log-period histogram over 0.5-30 d; reflect at the edges (mode='nearest' made the edge bins
    # their own median, so a spike against the 30-d cap could never be flagged); periods outside the range are not
    # in any pile-up (they were clipped into the edge bins)
    from scipy.ndimage import median_filter
    lb = np.linspace(math.log(0.5), math.log(30), 301)
    h, _ = np.histogram([math.log(o['period_d']) for o in rows if 0.5 <= o['period_d'] <= 30], lb)
    base = median_filter(h.astype(float), size=31, mode='reflect')
    pile = (h > 3 * np.maximum(base, 1)) & (h >= 20)
    for r in rows:
        inr = 0.5 <= r['period_d'] <= 30
        b = min(int(np.searchsorted(lb, math.log(r['period_d']), side='right')) - 1, len(h) - 1) if inr else -1
        r['pileup'] = int(inr and bool(pile[b]))
        if r['cls'] == 'new' and (r.pop('_chance') or r['pileup']): r['cls'] = 'systematic'
        r.pop('_chance', None)
rows.sort(key=lambda r: (r['cls'], -r['mes']))
with open(a.out, 'w', newline='') as fh:
    w = csv.writer(fh)
    w.writerow(['kic', 'gaia', 'G', 'role', 'tpf_target', 'nn_koi', 'psffrac', 'pass', 'mes', 'period_d', 'epoch_mjd', 'duration_h',
                'n_events', 'class', 'leak_match', 'betka_match', 'coincident_sources', 'own_kic', 'dr25_target']
               + (['coincident_expected', 'period_pileup'] if a.chance_coinc else []) + ['known_period_only'])
    for r in rows:
        w.writerow([r['pid'], r['gaia'], r['G'], r['role'], r['tpf'], r['nn'], r['psffrac'], r['pass_'], r['mes'], r['period_d'],
                    r['epoch_mjd'], r['duration_h'], r['nev'], r['cls'], r['leak'], r['betka'], r['coinc'],
                    r['own'] or '', int(r['own'] in targets)] + ([r['coinc_exp'], r['pileup']] if a.chance_coinc else [])
                   + [r.get('ponly', '')])

ok = collections.Counter(v for v in st.values())
print(f'status: {dict(ok)}  (of {len(src)} listed)')
for role in sorted({s['role'] for s in src.values()}):   # nn, field, or 'stage' for stage lists
    n_ok = sum(1 for p, v in st.items() if v == 'ok' and src[p]['role'] == role)
    c = collections.Counter(r['cls'] for r in rows if r['role'] == role)
    stars = len({r['pid'] for r in rows if r['role'] == role})
    print(f'{role:5s}: searched ok {n_ok}, stars with a detection >= {a.min_mes} {stars}, detections {dict(c)}')
if a.invert:
    sti, deti = read(a.invert)
    n_ok = sum(1 for v in sti.values() if v == 'ok')
    print(f'inverted control: searched ok {n_ok}, stars with a detection >= {a.min_mes} {len(deti)}, '
          f'detections {sum(len(v) for v in deti.values())}')
print(f'-> {a.out}')
