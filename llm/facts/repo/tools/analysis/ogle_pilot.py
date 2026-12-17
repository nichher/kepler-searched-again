#!/usr/bin/env python3
"""Microlensing pilot, part B: can a simple, automatic fit find known microlensing planets in public OGLE
alert-system (EWS) photometry?

Sample (all OGLE-IV EWS events, 2011-2019):
  planets   hosts of microlensing planets in the NASA Exoplanet Archive (pscomppars, discoverymethod
            Microlensing) whose name is an OGLE-YYYY-BLG-NNNN event (planets named only by KMTNet or MOA
            are left out: their OGLE number, if any, is not in the table);
  ffp       short events published as free-floating-planet candidates (--ffp);
  control   --n-control random event numbers per year, 2016-2019, not in the lists above (mostly single
            lenses; a few percent are binary stars, whose caustics are real anomalies too).
For each event: download phot.dat (HJD, I mag, error, seeing, sky), fit a point-source point-lens model
(t0, tE, u0; source and blend flux linear), rescale the errors so the residuals' robust scatter is 1,
then scan the residuals within 2 tE of the peak for a localised deviation: a Gaussian bump or dip of
width 0.02-2 d at every data time, Delta chi2 = (sum r g)^2 / sum g^2 (r = normalised residuals), with
at least 4 points above half its peak. The PSPL fit is redone with the best window masked and the scan
repeated (an anomaly pulls the first fit). Output: OUT/ogle_events.csv (one line per event), the
anomaly statistic's distribution for each group, and OUT/kmt_probe.txt: what KMTNet's public pages serve.
Only numpy and scipy. Network: exoplanetarchive.ipac.caltech.edu, ogle.astrouw.edu.pl, kmtnet.kasi.re.kr.
"""
import argparse, csv, io, math, os, re, sys, time, urllib.error, urllib.parse, urllib.request

import numpy as np
from scipy.optimize import least_squares

EWS = 'https://ogle.astrouw.edu.pl/ogle4/ews/{y}/blg-{n:04d}/phot.dat'
TAP = 'https://exoplanetarchive.ipac.caltech.edu/TAP/sync'
FFP = ['OGLE-2012-BLG-1323', 'OGLE-2016-BLG-1540', 'OGLE-2016-BLG-1928', 'OGLE-2019-BLG-0551']
WIDTHS = (0.02, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0)


def get(url, tries=4):
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers={'User-Agent': 'kepler-tps-rewrite microlensing pilot'})
            return urllib.request.urlopen(req, timeout=60).read()
        except urllib.error.HTTPError as e:
            if e.code < 500 or i == tries - 1:
                raise
        except (urllib.error.URLError, TimeoutError, ConnectionError, OSError):
            if i == tries - 1:
                raise
        time.sleep(2 ** i)


def planet_hosts():
    q = ("select pl_name,hostname,disc_year,pl_bmasse,pl_orbsmax from pscomppars "
         "where discoverymethod='Microlensing'")
    txt = get(f'{TAP}?query={urllib.parse.quote(q)}&format=csv').decode()
    rows = list(csv.DictReader(io.StringIO(txt)))
    hosts = {}
    for r in rows:
        m = re.search(r'OGLE-(\d{4})-BLG-(\d{3,4})', r['hostname'])
        if not m:
            continue
        y, n = int(m.group(1)), int(m.group(2))
        if 2011 <= y <= 2019:
            hosts.setdefault((y, n), []).append(r)
    return hosts, len(rows)


def A(u):
    return (u * u + 2) / (u * np.sqrt(u * u + 4))


def pspl_fit(t, F, s, t0g, mask=None):
    """Best PSPL (t0, tE, u0) with source/blend flux solved linearly; coarse grid then least squares."""
    use = np.ones(t.size, bool) if mask is None else mask

    def lin(p):
        t0, ltE, u0 = p
        a = A(np.sqrt(u0 * u0 + ((t[use] - t0) / math.exp(ltE)) ** 2))
        X = np.vstack([a, np.ones_like(a)]).T / s[use, None]
        coef, *_ = np.linalg.lstsq(X, F[use] / s[use], rcond=None)
        return coef, F[use] / s[use] - X @ coef
    best = None
    for ltE in np.log([0.1, 0.3, 1, 3, 10, 30, 100]):
        for u0 in (0.01, 0.05, 0.2, 0.5, 1.0):
            r = lin((t0g, ltE, u0))[1]
            c2 = float(r @ r)
            if best is None or c2 < best[0]:
                best = (c2, (t0g, ltE, u0))
    p0 = best[1]
    r = least_squares(lambda p: lin(p)[1], p0, bounds=([t0g - 50, math.log(0.01), 1e-4], [t0g + 50, math.log(500), 3]),
                      x_scale=[1.0, 0.3, 0.05], max_nfev=2000)
    coef, _ = lin(r.x)
    t0, ltE, u0 = r.x
    model = coef[0] * A(np.sqrt(u0 * u0 + ((t - t0) / math.exp(ltE)) ** 2)) + coef[1]
    return dict(t0=float(t0), tE=float(math.exp(ltE)), u0=float(u0), fs=float(coef[0]), fb=float(coef[1])), model


def scan(t, r, sel):
    """Best localised bump/dip in normalised residuals r over the points in sel. Returns (dchi2, tc, w, amp)."""
    best = (0.0, float('nan'), float('nan'), 0.0)
    ts, rs = t[sel], r[sel]
    for w in WIDTHS:
        for tc in ts:
            g = np.exp(-0.5 * ((ts - tc) / w) ** 2)
            m = g > 0.01
            if (g > 0.5).sum() < 4:
                continue
            num = float(np.dot(rs[m], g[m])); den = float(np.dot(g[m], g[m]))
            d = num * num / den
            if d > best[0]:
                best = (d, float(tc), w, num / den)
    return best


def analyse(txt):
    d = np.loadtxt(io.StringIO(txt), usecols=(0, 1, 2))
    d = d[np.isfinite(d).all(axis=1)]
    t, mag, em = d[:, 0] - 2450000, d[:, 1], d[:, 2]
    F = 10 ** (-0.4 * (mag - 18)); s = 0.4 * math.log(10) * F * np.clip(em, 0.003, None)
    # peak guess: highest 5-point running median
    o = np.argsort(t); t, F, s = t[o], F[o], s[o]
    k = 5
    sm = np.array([np.median(F[max(0, i - k // 2):i + k // 2 + 1]) for i in range(F.size)])
    t0g = float(t[np.argmax(sm)])
    keep = np.abs(t - t0g) < 400                       # the event's season and the next/previous one
    t, F, s = t[keep], F[keep], s[keep]
    par, model = pspl_fit(t, F, s, t0g)
    r = (F - model) / s
    k_err = 1.4826 * np.median(np.abs(r - np.median(r)))
    k_err = max(k_err, 1.0)
    r /= k_err
    sel = np.abs(t - par['t0']) <= max(2 * par['tE'], 1.0)
    d1 = scan(t, r, sel)
    # refit with the anomaly window masked, rescan (an anomaly drags the first PSPL fit)
    if np.isfinite(d1[1]):
        mask = np.abs(t - d1[1]) > 2 * d1[2]
        try:
            par2, model2 = pspl_fit(t, F, s, par['t0'], mask)
            r2 = (F - model2) / s / k_err
            sel2 = np.abs(t - par2['t0']) <= max(2 * par2['tE'], 1.0)
            d2 = scan(t, r2, sel2)
            if d2[0] > d1[0]:
                par, d1 = par2, d2
        except (ValueError, np.linalg.LinAlgError):
            pass
    chi2_pspl = float(np.sum(r[sel] ** 2))
    npk = int(sel.sum())
    return dict(npts=int(t.size), npeak=npk, err_scale=round(float(k_err), 3), chi2dof_peak=round(chi2_pspl / max(1, npk - 3), 3),
                t0=round(par['t0'], 4), tE=round(par['tE'], 4), u0=round(par['u0'], 5),
                Amax=round(float(A(max(par['u0'], 1e-4))), 2),
                anom_dchi2=round(d1[0], 1), anom_t=round(d1[1], 4), anom_w=d1[2], anom_amp=round(d1[3], 3))


def kmt_probe(out):
    lines = []
    for url in ('https://kmtnet.kasi.re.kr/ulens/', 'https://kmtnet.kasi.re.kr/~ulens/',
                'https://kmtnet.kasi.re.kr/ulens/event/2019/', 'https://kmtnet.kasi.re.kr/~ulens/event/2019/'):
        try:
            b = get(url, tries=2)
            lines.append(f'== {url} OK {len(b)} bytes\n' + b[:6000].decode('utf-8', 'replace'))
        except Exception as e:  # noqa: BLE001
            lines.append(f'== {url} FAILED {type(e).__name__}: {e}')
    open(os.path.join(out, 'kmt_probe.txt'), 'w').write('\n\n'.join(lines))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', required=True)
    ap.add_argument('--n-control', type=int, default=40)
    ap.add_argument('--seed', type=int, default=20261217)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    kmt_probe(a.out)
    hosts, nall = planet_hosts()
    print(f'{nall} microlensing planets in the archive; {len(hosts)} OGLE-IV EWS host events (2011-2019)', flush=True)
    events = [(y, n, 'planet', ';'.join(r['pl_name'] for r in rs)) for (y, n), rs in sorted(hosts.items())]
    for name in FFP:
        y, n = int(name[5:9]), int(name[-4:])
        if (y, n) not in hosts:
            events.append((y, n, 'ffp', name))
    rng = np.random.default_rng(a.seed)
    taken = {(y, n) for y, n, _, _ in events}
    for y in (2016, 2017, 2018, 2019):
        cnt = 0
        for n in rng.permutation(np.arange(1, 1400)):
            if (y, int(n)) not in taken:
                events.append((y, int(n), 'control', '')); cnt += 1
                if cnt >= a.n_control:
                    break
    rows = []
    for y, n, grp, name in events:
        row = dict(event=f'OGLE-{y}-BLG-{n:04d}', group=grp, planets=name)
        try:
            txt = get(EWS.format(y=y, n=n)).decode('utf-8', 'replace')
            row.update(analyse(txt)); row['status'] = 'ok'
        except urllib.error.HTTPError as e:
            row['status'] = f'http{e.code}'
        except Exception as e:  # noqa: BLE001 - one bad event must not stop the pilot
            row['status'] = f'error:{type(e).__name__}:{e}'[:120]
        rows.append(row)
        print(row['event'], grp, row['status'], row.get('tE'), row.get('anom_dchi2'), flush=True)
    keys = []
    for r in rows:
        for k in r:
            if k not in keys:
                keys.append(k)
    with open(os.path.join(a.out, 'ogle_events.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=keys); w.writeheader(); w.writerows(rows)
    # summary: fraction above several thresholds, per group
    lines = []
    for thr in (25, 50, 100, 200, 500, 1000):
        parts = []
        for g in ('planet', 'ffp', 'control'):
            v = [r['anom_dchi2'] for r in rows if r['group'] == g and r.get('status') == 'ok']
            if v:
                parts.append(f'{g} {sum(x >= thr for x in v)}/{len(v)}')
        lines.append(f'anomaly dchi2 >= {thr}: ' + ', '.join(parts))
    open(os.path.join(a.out, 'summary.txt'), 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))


if __name__ == '__main__':
    sys.exit(main())
