#!/usr/bin/env python3
"""Per-event check of a few-event periodic signal against detector systematics (rolling band, scattered
light, other common-mode dips).

Usage: event_systematics.py KIC P_D EPOCH_MJD DUR_H [--out DIR] [--cache DIR] [--radius 0.35] [--nmax 30]

For every predicted transit inside the mission:
  target     PDCSAP and SAP depth and SNR of the event (local quadratic over +-max(1.5 d, 3 T14) with
             |dt| < T14 left out; error = scatter of out-of-transit means of T14-long windows within
             +-6 d, so red noise counts), with q == 0 cadences and again with the two rolling-band bits
             allowed; quality bits in transit (131072 rolling band in optimal aperture, 262144 rolling band
             in full mask, Kepler Archive Manual table 2-3); random-epoch calibration in the same quarter
             (fraction of 300 random times in that quarter whose |SNR| reaches the event's).
  background FLUX_BKG of the target pixel file summed over the optimal aperture: excursion at the event in
             units of its local scatter (rolling band and scattered light appear in the background).
  neighbours DR25 Kepler targets near the target on the sky (NASA Exoplanet Archive keplerstellar), the
             same quarter's light curve file, kept only when its CHANNEL equals the target's in that
             quarter (same CCD output: rolling band is common-mode there). Each neighbour's event SNR at
             the target's time and T14, and the same at random times; common mode = neighbours dipping
             together (median SNR, count >= 3 sigma against the random-time rate).
Writes DIR/events.json, DIR/neighbours.csv and DIR/events.png.
"""
import argparse, csv, json, math, os, re, sys, urllib.parse
import numpy as np
from astropy.io import fits
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vet_events import fetch, S3, BKJD_TO_MJD, _get  # noqa: E402
from diff_image import tpf_for  # noqa: E402
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402

RB = 131072 | 262144


def read(path):
    with fits.open(path) as h:
        d = h[1].data; h0 = h[0].header
        t = np.asarray(d['TIME'], float)
        out = dict(t=t, pdc=np.asarray(d['PDCSAP_FLUX'], float), sap=np.asarray(d['SAP_FLUX'], float),
                   q=np.asarray(d['SAP_QUALITY'], np.int64), quarter=h0.get('QUARTER'), channel=h0.get('CHANNEL'),
                   module=h0.get('MODULE'), output=h0.get('OUTPUT'), skygroup=h0.get('SKYGROUP'),
                   ra=h0.get('RA_OBJ'), dec=h0.get('DEC_OBJ'), kepmag=h0.get('KEPMAG'))
    return out


def ev_stats(t, f, ok, tc, T, ntrial=0, rng=None):
    """depth (ppm), err, snr of a dip at tc (BKJD); with ntrial, also SNRs at random times in the series."""
    def one(tc_):
        dt = t - tc_
        w = max(1.5, 3 * T)
        fit = ok & (np.abs(dt) < w) & (np.abs(dt) >= T)
        inn = ok & (np.abs(dt) < 0.5 * T)
        if fit.sum() < 20 or inn.sum() < max(2, int(0.4 * T / 0.0204)):
            return None
        c = np.polyfit(dt[fit], f[fit], 2)
        base = np.polyval(c, dt)
        r = f / base - 1
        dep = -np.nanmean(r[inn])
        # noise: means of T-long windows out of transit within +-6 d (each detrended the same way locally)
        nb = ok & (np.abs(dt) < 6) & (np.abs(dt) >= T)
        if nb.sum() < 40:
            return None
        cl = np.polyfit(dt[nb], f[nb], 3)
        rr = f[nb] / np.polyval(cl, dt[nb]) - 1
        edges = np.arange(dt[nb].min(), dt[nb].max(), T)
        idx = np.digitize(dt[nb], edges)
        nin = inn.sum()
        means = [rr[idx == k].mean() for k in np.unique(idx) if (idx == k).sum() >= max(2, 0.6 * nin)]
        if len(means) < 6:
            return None
        err = 1.4826 * np.median(np.abs(np.array(means) - np.median(means)))
        err = max(err, np.nanstd(rr) / math.sqrt(nin))
        return dict(depth_ppm=round(1e6 * dep, 1), err_ppm=round(1e6 * err, 1), snr=round(dep / err, 2), n_in=int(nin))
    res = one(tc)
    if not ntrial:
        return res
    lo, hi = np.nanmin(t[ok]) + 1.5, np.nanmax(t[ok]) - 1.5
    snrs = []
    for x in rng.uniform(lo, hi, ntrial):
        if abs(x - tc) < 2 * T:
            continue
        s = one(x)
        if s:
            snrs.append(s['snr'])
    return res, np.array(snrs)


def neighbours_query(ra, dec, radius):
    dra = radius / max(0.05, math.cos(math.radians(dec)))
    q = ("select kepid,ra,dec,kepmag from keplerstellar where st_delivname='q1_q17_dr25_stellar' "
         f"and ra between {ra - dra} and {ra + dra} and dec between {dec - radius} and {dec + radius}")
    txt = _get('https://exoplanetarchive.ipac.caltech.edu/TAP/sync?' + urllib.parse.urlencode({'query': q, 'format': 'csv'})).decode()
    rows = list(csv.DictReader(txt.splitlines()))
    out = []
    for r in rows:
        try:
            k, a, d = int(r['kepid']), float(r['ra']), float(r['dec'])
        except (ValueError, KeyError):
            continue
        sep = math.degrees(math.acos(min(1, math.sin(math.radians(dec)) * math.sin(math.radians(d))
                                         + math.cos(math.radians(dec)) * math.cos(math.radians(d)) * math.cos(math.radians(a - ra)))))
        out.append((sep, k, r.get('kepmag')))
    return sorted(out)


def quarter_file(kic, stamp, cache):
    kp = f'{kic:09d}'
    d = os.path.join(cache, 'nb', kp); os.makedirs(d, exist_ok=True)
    p = os.path.join(d, f'kplr{kp}-{stamp}_llc.fits')
    if not os.path.exists(p):
        try:
            b = _get(f'{S3}/kepler/public/lightcurves/{kp[:4]}/{kp}/kplr{kp}-{stamp}_llc.fits', tries=3)
        except Exception:
            return None
        tmp = p + f'.{os.getpid()}.part'
        open(tmp, 'wb').write(b); os.replace(tmp, p)
    return p


def bkg_stats(kic, tc_mjd, T, cache):
    p = tpf_for(kic, tc_mjd, cache)
    with fits.open(p) as h:
        d = h[1].data; ap = (h[2].data & 2) > 0
        t = np.asarray(d['TIME'], float); q = np.asarray(d['QUALITY'], np.int64)
        b = np.nansum(np.asarray(d['FLUX_BKG'], float)[:, ap], axis=1)
        fl = np.nansum(np.asarray(d['FLUX'], float)[:, ap], axis=1)
    tc = tc_mjd - BKJD_TO_MJD
    ok = (q == 0) & np.isfinite(t) & np.isfinite(b)
    dt = t - tc
    near = ok & (np.abs(dt) < 6) & (np.abs(dt) >= T)
    inn = ok & (np.abs(dt) < 0.5 * T)
    if near.sum() < 40 or inn.sum() < 2:
        return dict(error='too few cadences'), None
    c = np.polyfit(dt[near], b[near], 3)
    r = b - np.polyval(c, dt)
    sc = 1.4826 * np.median(np.abs(r[near] - np.median(r[near])))
    exc = np.mean(r[inn]); err = sc / math.sqrt(inn.sum())
    win = ok & (np.abs(dt) < 3)
    return (dict(bkg_level_e_s=round(float(np.median(b[near])), 1), bkg_excursion_e_s=round(float(exc), 2),
                 bkg_excursion_sigma=round(float(exc / err), 2) if err > 0 else None,
                 bkg_over_flux_ppm=round(float(1e6 * exc / np.nanmedian(fl[near])), 1),
                 bkg_max_abs_sigma_pm3d=round(float(np.max(np.abs(r[win])) / sc), 1) if sc > 0 else None),
            (dt[win], r[win] / sc))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('kic', type=int); ap.add_argument('P', type=float); ap.add_argument('epoch_mjd', type=float)
    ap.add_argument('dur_h', type=float)
    ap.add_argument('--out', default='evsys'); ap.add_argument('--cache', default='lc_cache')
    ap.add_argument('--radius', type=float, default=0.35); ap.add_argument('--nmax', type=int, default=30)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    rng = np.random.default_rng(a.kic)
    T = a.dur_h / 24
    files = fetch(a.kic, a.cache)
    lcs = [(f, read(f)) for f in files]
    tmin = min(np.nanmin(l['t']) for _, l in lcs); tmax = max(np.nanmax(l['t']) for _, l in lcs)
    ep = a.epoch_mjd - BKJD_TO_MJD
    n0, n1 = math.ceil((tmin - ep) / a.P), math.floor((tmax - ep) / a.P)
    print(f'KIC {a.kic}: {len(files)} files, BKJD {tmin:.1f}-{tmax:.1f}; predicted events n={n0}..{n1}')
    quarters = sorted({l['quarter'] for _, l in lcs})
    ra, dec = lcs[0][1]['ra'], lcs[0][1]['dec']
    try:
        nbl = neighbours_query(ra, dec, a.radius)
    except Exception as e:
        print('neighbour query failed:', e); nbl = []
    nbl = [x for x in nbl if x[1] != a.kic]
    print(f'{len(nbl)} DR25 targets within {a.radius} deg; quarters observed: {quarters}')
    events, nbrows, plotdata = [], [], []
    for n in range(n0, n1 + 1):
        tc = ep + n * a.P
        cover = [(f, l) for f, l in lcs if np.nanmin(l['t']) - 0.5 <= tc <= np.nanmax(l['t']) + 0.5]
        e = dict(n=n, t_bkjd=round(tc, 4), t_mjd=round(tc + BKJD_TO_MJD, 4))
        if not cover:
            # which quarter gap?
            e['data'] = 'no light curve file covers this time (quarter not observed / gap)'
            events.append(e); print(e); continue
        f, l = cover[0]
        stamp = re.search(r'-(\d+)_llc', os.path.basename(f)).group(1)
        e.update(quarter=l['quarter'], channel=l['channel'], module=l['module'], output=l['output'], skygroup=l['skygroup'])
        t = l['t']; fin = np.isfinite(t) & np.isfinite(l['pdc'])
        inn = np.isfinite(t) & (np.abs(t - tc) < 0.5 * T)
        e['n_cad_in_transit'] = int(inn.sum()); e['n_cad_in_transit_q0'] = int((inn & (l['q'] == 0) & fin).sum())
        bits = {}
        for qq in l['q'][inn]:
            for b in range(21):
                if qq >> b & 1:
                    bits[1 << b] = bits.get(1 << b, 0) + 1
        e['quality_bits_in_transit'] = {str(k): v for k, v in sorted(bits.items())}
        near = np.isfinite(t) & (np.abs(t - tc) < 3)
        e['rolling_band_cadences_pm3d'] = int((near & ((l['q'] & RB) > 0)).sum())
        ok0 = fin & (l['q'] == 0)
        okrb = fin & ((l['q'] & ~RB) == 0)
        for lab, fl, okm in (('pdc', l['pdc'], ok0), ('sap', l['sap'], ok0), ('pdc_rb_allowed', l['pdc'], okrb)):
            r = ev_stats(t, fl, okm & np.isfinite(fl), tc, T, ntrial=300 if lab == 'pdc' else 0, rng=rng)
            if lab == 'pdc':
                r, snrs = r
                if r and len(snrs):
                    e['pdc_random_frac_ge'] = round(float(np.mean(np.abs(snrs) >= abs(r['snr']))), 4)
                    e['pdc_random_snr_std'] = round(float(np.std(snrs)), 2)
                    e['pdc_random_snr_max_dip'] = round(float(np.max(snrs)), 2)
                    e['pdc_random_n'] = int(len(snrs))
            e[lab] = r
        try:
            bs, bcurve = bkg_stats(a.kic, tc + BKJD_TO_MJD, T, a.cache)
        except Exception as ex:
            bs, bcurve = dict(error=str(ex)[:120]), None
        e['background'] = bs
        # neighbours on the same channel in this quarter
        nsn, nrand, kept, tried = [], [], 0, 0
        stack = []
        for sep, k, km in nbl:
            if kept >= a.nmax or tried >= 4 * a.nmax:
                break
            tried += 1
            p = quarter_file(k, stamp, a.cache)
            if p is None:
                continue
            try:
                m = read(p)
            except Exception:
                continue
            if m['channel'] != l['channel']:
                continue
            mt = m['t']; mok = np.isfinite(mt) & np.isfinite(m['pdc']) & (m['q'] == 0)
            r = ev_stats(mt, m['pdc'], mok, tc, T, ntrial=60, rng=rng)
            rs = ev_stats(mt, m['sap'], mok & np.isfinite(m['sap']), tc, T)
            if r[0] is None:
                continue
            kept += 1
            nsn.append(r[0]['snr']); nrand.extend(r[1].tolist())
            mnear = np.isfinite(mt) & (np.abs(mt - tc) < 3)
            nbrows.append(dict(event=n, kic=k, sep_deg=round(sep, 4), kepmag=km, channel=m['channel'],
                               pdc_depth_ppm=r[0]['depth_ppm'], pdc_snr=r[0]['snr'],
                               sap_snr=rs['snr'] if rs else '', rb_cad_pm3d=int((mnear & ((m['q'] & RB) > 0)).sum()),
                               rb_cad_in_transit=int(((np.abs(mt - tc) < 0.5 * T) & ((m['q'] & RB) > 0)).sum())))
            w = mok & (np.abs(mt - tc) < 3)
            if w.sum() > 50:
                dt = mt[w] - tc; fit = np.abs(dt) >= T
                c = np.polyfit(dt[fit], m['pdc'][w][fit], 2)
                rr = m['pdc'][w] / np.polyval(c, dt) - 1
                sc = 1.4826 * np.median(np.abs(rr[fit] - np.median(rr[fit])))
                stack.append((dt, rr / sc))
        nsn = np.array(nsn); nrand = np.array(nrand)
        e['neighbours'] = dict(n_same_channel=int(len(nsn)), tried=tried,
                               median_snr=round(float(np.median(nsn)), 2) if len(nsn) else None,
                               n_snr_ge3=int((nsn >= 3).sum()), n_snr_le_m3=int((nsn <= -3).sum()),
                               random_rate_snr_ge3=round(float(np.mean(nrand >= 3)), 4) if len(nrand) else None,
                               random_median_snr=round(float(np.median(nrand)), 2) if len(nrand) else None,
                               n_with_rb_flags_pm3d=sum(1 for r in nbrows if r['event'] == n and r['rb_cad_pm3d'] > 0),
                               n_with_rb_flags_in_transit=sum(1 for r in nbrows if r['event'] == n and r['rb_cad_in_transit'] > 0))
        if len(nsn) and len(nrand):
            from scipy import stats
            e['neighbours']['p_binom_ge3'] = float(stats.binom.sf(int((nsn >= 3).sum()) - 1, len(nsn), max(1e-4, np.mean(nrand >= 3))))
        events.append(e)
        print(json.dumps(e))
        w = np.isfinite(t) & np.abs(t - tc).__lt__(3) & ok0
        plotdata.append((n, tc, t[w] - tc, l['pdc'][w], l['sap'][w], stack, bcurve))
    json.dump(dict(kic=a.kic, P=a.P, epoch_mjd=a.epoch_mjd, dur_h=a.dur_h, ra=ra, dec=dec, quarters=quarters,
                   events=events), open(os.path.join(a.out, 'events.json'), 'w'), indent=1, default=str)
    if nbrows:
        with open(os.path.join(a.out, 'neighbours.csv'), 'w', newline='') as fh:
            wr = csv.DictWriter(fh, fieldnames=list(nbrows[0])); wr.writeheader(); wr.writerows(nbrows)
    if plotdata:
        fig, ax = plt.subplots(3, len(plotdata), figsize=(5 * len(plotdata), 9), squeeze=False)
        for j, (n, tc, dt, pdc, sap, stack, bc) in enumerate(plotdata):
            ax[0, j].plot(dt, pdc / np.nanmedian(pdc), '.', ms=2, label='PDC')
            ax[0, j].plot(dt, sap / np.nanmedian(sap) - 0.006, '.', ms=2, label='SAP - 0.006')
            ax[0, j].axvspan(-T / 2, T / 2, color='r', alpha=0.15); ax[0, j].legend(fontsize=7)
            ax[0, j].set_title(f'KIC {a.kic} event {n} (BKJD {tc:.2f})', fontsize=9)
            for sdt, sv in stack:
                ax[1, j].plot(sdt, sv, '-', lw=0.3, color='0.7')
            if stack:
                g = np.linspace(-3, 3, 289)
                med = np.nanmedian([np.interp(g, s[0], s[1], left=np.nan, right=np.nan) for s in stack], axis=0)
                ax[1, j].plot(g, med, 'k-', lw=1.2)
            ax[1, j].axvspan(-T / 2, T / 2, color='r', alpha=0.15); ax[1, j].set_ylim(-6, 6)
            ax[1, j].set_title(f'{len(stack)} same-channel neighbours (PDC, sigma units; black = median)', fontsize=8)
            if bc is not None:
                ax[2, j].plot(bc[0], bc[1], '.', ms=2)
            ax[2, j].axvspan(-T / 2, T / 2, color='r', alpha=0.15)
            ax[2, j].set_title('aperture background (FLUX_BKG), sigma units', fontsize=8); ax[2, j].set_xlabel('days from event')
        fig.tight_layout(); fig.savefig(os.path.join(a.out, 'events.png'), dpi=90)


if __name__ == '__main__':
    main()
