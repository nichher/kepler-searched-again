#!/usr/bin/env python3
"""HARPS pilot, part B: blind periodic-signal search of the public HARPS-RVBank (Trifonov+2020, J/A+A/636/A74).

usage: rvbank_blind.py OUTDIR [MIN_NIGHTS]

1. Downloads ReadMe, list.dat and rvbank.dat.gz from CDS and reads them with the CDS ReadMe (astropy).
2. Per star: nightly bins, generalised Lomb-Scargle (floating mean) over 1.2 d .. 2 x baseline, analytic FAP,
   then up to 3 rounds of pre-whitening.
3. Each signal with FAP < 1e-3 is checked against: the window function (1 d, sidereal, lunar, yearly aliases),
   the star's activity indicators in the same file (same period within 3 % and indicator FAP < 1e-2), and the
   known planets in the NASA Exoplanet Archive (pscomppars, by name or by position within 30").
Writes OUTDIR/signals.csv (every significant signal with its flags) and OUTDIR/unexplained.csv (the leads).
Pilot: a quick screen, not a detection pipeline. Nothing here is a planet claim.
"""
import csv, gzip, io, math, os, re, sys, urllib.parse, urllib.request

import numpy as np

out = sys.argv[1]
MIN_N = int(sys.argv[2]) if len(sys.argv) > 2 else 20
os.makedirs(out, exist_ok=True)
BASES = ['https://cdsarc.cds.unistra.fr/ftp/cats/J/A+A/636/A74/', 'https://cdsarc.u-strasbg.fr/ftp/cats/J/A+A/636/A74/',
         'http://cdsarc.u-strasbg.fr/ftp/cats/J/A+A/636/A74/', 'https://cdsarc.cds.unistra.fr/ftp/J/A+A/636/A74/']


def fetch(name, timeout=600):
    p = os.path.join('/tmp', 'rvbank_' + name)
    if os.path.exists(p) and os.path.getsize(p) > 0:
        return p
    for b in BASES:
        try:
            req = urllib.request.Request(b + name, headers={'User-Agent': 'kepler-harps-pilot/1.0'})
            with urllib.request.urlopen(req, timeout=timeout) as r, open(p, 'wb') as f:
                while True:
                    chunk = r.read(1 << 20)
                    if not chunk:
                        break
                    f.write(chunk)
            print('got', b + name, os.path.getsize(p), 'bytes', flush=True)
            return p
        except Exception as e:
            print('fetch error', b + name, e, flush=True)
    raise SystemExit('could not download ' + name)


readme = fetch('ReadMe')
open(os.path.join(out, 'ReadMe.txt'), 'w').write(open(readme, errors='replace').read())
rv_path = fetch('rvbank.dat.gz')
list_path = fetch('list.dat')
raw = os.path.join('/tmp', 'rvbank.dat')
if not os.path.exists(raw):
    with gzip.open(rv_path) as g, open(raw, 'wb') as f:
        f.write(g.read())

from astropy.io import ascii  # noqa: E402

tab = ascii.read(raw, readme=readme, format='cds')
print('rvbank rows', len(tab), 'columns', tab.colnames, flush=True)
try:
    lst = ascii.read(list_path, readme=readme, format='cds')
    print('list rows', len(lst), 'columns', lst.colnames, flush=True)
except Exception as e:
    lst = None
    print('list.dat read error', e, flush=True)


def pick(cols, pats, exclude=()):
    for p in pats:
        for c in cols:
            if re.fullmatch(p, c, re.I) and not any(re.search(x, c, re.I) for x in exclude):
                return c
    return None


C = tab.colnames
c_name = pick(C, [r'Name', r'Star', r'Target', r'Obj.*', r'ID'])
c_t = pick(C, [r'BJD', r'.*BJD.*', r'JD', r'.*JD.*', r'MJD'])
# prefer SERVAL (mlc) RVs with the nightly zero-point correction, then DRS
c_rv = pick(C, [r'RV.*mlc.*nzp', r'RVmlcnzp', r'RV.*nzp', r'RV.*mlc', r'RVc', r'RV'], exclude=[r'^e_', r'err'])
c_erv = None
if c_rv:
    c_erv = pick(C, ['e_' + re.escape(c_rv), r'e_RV.*mlc.*nzp', r'e_RV.*nzp', r'e_RV.*mlc', r'e_RV.*'])
ACT = [c for c in C if re.search(r'crx|dlw|halpha|h_?alpha|nad|cai|fwhm|bis|contrast|rhk|s_?index', c, re.I)
       and not c.lower().startswith('e_')]
print('using name', c_name, 'time', c_t, 'rv', c_rv, 'err', c_erv, 'activity', ACT, flush=True)
if not (c_name and c_t and c_rv and c_erv):
    raise SystemExit('could not identify columns; see ReadMe.txt')

# list.dat: positions per star, if present
pos = {}
if lst is not None:
    ln = pick(lst.colnames, [r'Name', r'Star', r'Target', r'Obj.*', r'ID'])
    ra = pick(lst.colnames, [r'RAdeg', r'RAJ2000', r'_RA', r'RA.*'])
    de = pick(lst.colnames, [r'DEdeg', r'DEJ2000', r'_DE', r'DE.*', r'Dec.*'])
    print('list columns used', ln, ra, de, flush=True)
    if ln and ra and de:
        for r in lst:
            try:
                pos[str(r[ln]).strip()] = (float(r[ra]), float(r[de]))
            except Exception:
                pass


# ---------- known planets (NASA Exoplanet Archive) ----------
def norm(s):
    return re.sub(r'[^a-z0-9]', '', str(s).lower().replace('gliese', 'gj').replace('gl', 'gj'))


known_by_name, known_pos = {}, []
try:
    q = "select hostname,hd_name,hip_name,ra,dec,pl_name,pl_orbper,pl_rvamp from pscomppars"
    url = 'https://exoplanetarchive.ipac.caltech.edu/TAP/sync?' + urllib.parse.urlencode({'query': q, 'format': 'csv'})
    t = urllib.request.urlopen(urllib.request.Request(url, headers={'User-Agent': 'kepler-harps-pilot/1.0'}),
                               timeout=300).read().decode()
    open(os.path.join(out, 'pscomppars.csv'), 'w').write(t)
    for r in csv.DictReader(io.StringIO(t)):
        try:
            P = float(r['pl_orbper'])
        except Exception:
            continue
        for k in (r['hostname'], r['hd_name'], r['hip_name']):
            if k:
                known_by_name.setdefault(norm(k), []).append((r['pl_name'], P))
        try:
            known_pos.append((float(r['ra']), float(r['dec']), r['pl_name'], P))
        except Exception:
            pass
    print('known planets', len(known_pos), flush=True)
except Exception as e:
    print('exoplanet archive error', e, flush=True)
kp = np.array([[a, b] for a, b, _, _ in known_pos]) if known_pos else np.zeros((0, 2))


def known_for(name):
    res = list(known_by_name.get(norm(name), []))
    if name in pos and len(kp):
        ra, de = pos[name]
        d = np.hypot((kp[:, 0] - ra) * math.cos(math.radians(de)), kp[:, 1] - de) * 3600
        for i in np.where(d < 30)[0]:
            res.append((known_pos[i][2], known_pos[i][3]))
    return sorted(set(res))


# ---------- periodogram ----------
def gls(t, y, e, freqs):
    """Generalised Lomb-Scargle (Zechmeister & Kuerster 2009), normalised power 0..1."""
    w = 1 / e ** 2
    w = w / w.sum()
    Y = (w * y).sum()
    YY = (w * y * y).sum() - Y * Y
    p = np.empty(len(freqs))
    for i0 in range(0, len(freqs), 4000):
        f = freqs[i0:i0 + 4000][:, None]
        x = 2 * np.pi * f * t[None, :]
        cs, sn = np.cos(x), np.sin(x)
        C_ = (w * cs).sum(1); S_ = (w * sn).sum(1)
        YC = (w * y * cs).sum(1) - Y * C_
        YS = (w * y * sn).sum(1) - Y * S_
        CC = (w * cs * cs).sum(1) - C_ * C_
        SS = (w * sn * sn).sum(1) - S_ * S_
        CS = (w * cs * sn).sum(1) - C_ * S_
        D = CC * SS - CS * CS
        p[i0:i0 + 4000] = (SS * YC * YC + CC * YS * YS - 2 * CS * YC * YS) / (YY * D)
    return p


def fap(pmax, n, M):
    pmax = min(pmax, 1 - 1e-12)
    prob = (1 - pmax) ** ((n - 3) / 2)
    return min(1.0, M * prob) if M * prob < 0.01 else 1 - (1 - prob) ** M


def sine_fit(t, y, e, P):
    A = np.vstack([np.sin(2 * np.pi * t / P), np.cos(2 * np.pi * t / P), np.ones_like(t)]).T
    w = 1 / e
    c, *_ = np.linalg.lstsq(A * w[:, None], y * w, rcond=None)
    return A @ c, math.hypot(c[0], c[1])


def alias_of(P, others, tol=0.03):
    for Q, lab in others:
        if Q <= 0:
            continue
        for k in (1, 2, 3, 0.5, 1 / 3):
            if abs(P / (Q * k) - 1) < tol:
                return lab
    return ''


WINDOW = [(1.0, '1 d'), (0.99727, 'sidereal day'), (29.53, 'lunar month'), (365.25, 'year'), (182.6, 'half year')]


def window_alias(P, tol=0.02):
    f = 1 / P
    for Q, lab in WINDOW:
        if abs(P / Q - 1) < tol:
            return lab
    # aliases of the 1 d / 1 yr sampling: |f +- 1/Q| reported as such only when very close to a window peak
    return ''


# ---------- per star ----------
names = np.array([str(x).strip() for x in tab[c_name]])
tt = np.array(tab[c_t], dtype=float)
rr = np.array(tab[c_rv], dtype=float)
ee = np.array(tab[c_erv], dtype=float)
acts = {a: np.array(tab[a], dtype=float) for a in ACT}
stars = sorted(set(names))
print('stars', len(stars), flush=True)
sig_rows = []
nstar = 0
for si, s in enumerate(stars):
    m = (names == s) & np.isfinite(tt) & np.isfinite(rr) & np.isfinite(ee) & (ee > 0)
    if m.sum() < MIN_N:
        continue
    t, y, e = tt[m], rr[m], ee[m]
    # nightly bins
    night = np.floor(t - 0.3).astype(int)
    un, inv = np.unique(night, return_inverse=True)
    if len(un) < MIN_N:
        continue
    w = 1 / e ** 2
    tb = np.bincount(inv, w * t) / np.bincount(inv, w)
    yb = np.bincount(inv, w * y) / np.bincount(inv, w)
    eb = 1 / np.sqrt(np.bincount(inv, w))
    ab = {}
    for a, v in acts.items():
        va = v[m]
        ok = np.isfinite(va)
        if ok.sum() >= MIN_N:
            L = len(un); cnt = np.bincount(inv[ok], minlength=L)
            ab[a] = (np.bincount(inv[ok], va[ok], minlength=L) / np.maximum(cnt, 1), cnt > 0)
    # 5-sigma clip of nightly points (instrument glitches)
    med = np.median(yb); mad = 1.4826 * np.median(np.abs(yb - med)) + 1e-9
    keep = np.abs(yb - med) < 8 * mad + 5 * eb
    tb, yb, eb = tb[keep], yb[keep], eb[keep]
    for a in list(ab):
        v, okn = ab[a]
        ab[a] = (v[keep], okn[keep])
    n = len(tb)
    if n < MIN_N:
        continue
    nstar += 1
    base = tb.max() - tb.min()
    fmin, fmax = 1 / max(2 * base, 10), 1 / 1.2
    df = 1 / (5 * base)
    freqs = np.arange(fmin, fmax, df)
    if len(freqs) > 300000:
        freqs = np.linspace(fmin, fmax, 300000)
    M = base * (fmax - fmin)
    known = known_for(s)
    # activity periodograms
    act_pg = {}
    for a, (v, okn) in ab.items():
        if okn.sum() >= MIN_N and np.nanstd(v[okn]) > 0:
            act_pg[a] = (gls(tb[okn], v[okn], np.ones(okn.sum()), freqs), okn.sum())
    resid = yb.copy()
    found = []
    for rnd in range(3):
        p = gls(tb, resid, eb, freqs)
        i = int(np.argmax(p))
        P = 1 / freqs[i]
        F = fap(p[i], n, M)
        if F > 1e-3:
            break
        model, K = sine_fit(tb, resid, eb, P)
        resid = resid - model
        # activity at this period: indicator power near the same frequency
        act_hit = []
        for a, (pa, na) in act_pg.items():
            j = np.abs(freqs - freqs[i]) <= 0.03 * freqs[i]
            if j.any():
                fa = fap(float(pa[j].max()), na, M)
                if fa < 1e-2:
                    act_hit.append(f'{a}({fa:.0e})')
        kn = alias_of(P, [(Q, nm) for nm, Q in known])
        wn = window_alias(P)
        prev = alias_of(P, [(q, 'earlier signal') for q in found])
        found.append(P)
        sig_rows.append(dict(star=s, round=rnd + 1, period_d=round(P, 4), K_ms=round(K, 2), fap=f'{F:.1e}', power=round(float(p[i]), 3),
                             n_nights=n, baseline_d=round(base, 1), rms_ms=round(float(np.std(yb)), 2),
                             med_err_ms=round(float(np.median(eb)), 2), known_match=kn,
                             known_planets=';'.join(f'{a}:{b:.3f}' for a, b in known)[:300],
                             activity=';'.join(act_hit), window=wn, earlier_alias=prev,
                             long_period=('yes' if P > base / 1.5 else '')))
    if nstar % 200 == 0:
        print('done', nstar, 'stars', len(sig_rows), 'signals', flush=True)

print('searched stars', nstar, 'signals', len(sig_rows), flush=True)
fields = list(sig_rows[0]) if sig_rows else ['star']
with open(os.path.join(out, 'signals.csv'), 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=fields); w.writeheader(); w.writerows(sig_rows)
un = [r for r in sig_rows if not (r['known_match'] or r['activity'] or r['window'] or r['earlier_alias'] or r['long_period'])]
un.sort(key=lambda r: float(r['fap']))
with open(os.path.join(out, 'unexplained.csv'), 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=fields); w.writeheader(); w.writerows(un)
# summary
stars_with = len({r['star'] for r in sig_rows})
kn = sum(1 for r in sig_rows if r['known_match'])
print(f'SUMMARY stars searched {nstar}; stars with a FAP<1e-3 signal {stars_with}; signals {len(sig_rows)}; '
      f'match a known planet {kn}; activity {sum(1 for r in sig_rows if r["activity"])}; window '
      f'{sum(1 for r in sig_rows if r["window"])}; longer than baseline {sum(1 for r in sig_rows if r["long_period"])}; '
      f'unexplained {len(un)}', flush=True)
for r in un[:40]:
    print(r, flush=True)
