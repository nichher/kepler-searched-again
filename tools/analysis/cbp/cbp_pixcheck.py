"""Pixel-level check of a single transit-like event on a Kepler target.

For the quarter holding the event it fetches the long-cadence light curve and the target pixel file from the
public STScI S3 mirror, then reports:
  * depth in PDCSAP and SAP, and quality flags within the event;
  * flux-weighted centroid (MOM_CENTR) and pointing (POS_CORR) shifts in-event vs. the nearby baseline,
    in pixels and in units of the baseline scatter of the mean;
  * a per-pixel difference image (baseline minus in-event): its flux-weighted centroid vs. the out-of-event
    image centroid (offset in pixels and arcsec, 3.98"/px), and the fraction of the dip carried by pixels
    outside the pipeline aperture;
  * same-channel neighbours (NNEIGH random long-cadence targets on the same CCD channel in that quarter,
    from the MAST Kepler data-search API): PDCSAP depth at the same time, and how many show a >= 3 sigma dip.
Downloaded files are only read as data (astropy.io.fits); nothing in them is executed.
Usage: cbp_pixcheck.py KIC T_BKJD DUR_H [NNEIGH]   -> JSON on stdout
"""
import io, json, re, sys, gzip, urllib.request, urllib.parse, numpy as np
from astropy.io import fits

S3 = 'https://stpubdata.s3.amazonaws.com'
QR = {1: (131.5, 165.0), 2: (169.5, 258.5), 3: (260.2, 349.5), 4: (352.4, 442.2), 5: (443.5, 538.2),
      6: (539.4, 629.3), 7: (630.2, 719.6), 8: (735.4, 802.3), 9: (808.5, 905.9), 10: (906.8, 1000.3),
      11: (1001.2, 1098.3), 12: (1099.4, 1182.0), 13: (1182.7, 1273.1), 14: (1274.1, 1371.3),
      15: (1373.0, 1471.1), 16: (1472.1, 1558.0), 17: (1559.2, 1591.0)}


def get(u, tries=4):
    for i in range(tries):
        try:
            return urllib.request.urlopen(u, timeout=120).read()
        except Exception:
            if i == tries - 1:
                raise


def quarter_of(t):
    for q, (a, b) in QR.items():
        if a - 0.5 <= t <= b + 0.5:
            return q
    raise ValueError('time outside Kepler quarters')


def search(params):
    u = 'https://archive.stsci.edu/kepler/data_search/search.php?' + urllib.parse.urlencode(
        dict(action='Search', outputformat='CSV', **params))
    lines = get(u).decode().strip().splitlines()
    if len(lines) < 3:
        return []
    hdr = lines[0].split(',')
    return [dict(zip(hdr, l.split(','))) for l in lines[2:]]


def fits_from(key):
    raw = get(f'{S3}/{key}')
    if key.endswith('.gz'):
        raw = gzip.decompress(raw)
    return fits.open(io.BytesIO(raw), memmap=False)


def lc_key(kic, ts):
    kp = f'{kic:09d}'
    return f'kepler/public/lightcurves/{kp[:4]}/{kp}/kplr{kp}-{ts}_llc.fits'


def tpf_key(kic, ts):
    kp = f'{kic:09d}'
    return f'kepler/public/target_pixel_files/{kp[:4]}/{kp}/kplr{kp}-{ts}_lpd-targ.fits.gz'


def windows(t, T, dur_d):
    inn = np.abs(t - T) <= dur_d / 2
    out = (np.abs(t - T) > dur_d / 2 + 0.1) & (np.abs(t - T) < dur_d / 2 + 1.0)
    return inn, out


def shift(x, inn, out):
    a, b = x[inn & np.isfinite(x)], x[out & np.isfinite(x)]
    if a.size < 2 or b.size < 10:
        return None
    d = np.mean(a) - np.mean(b)
    err = np.std(b) / np.sqrt(a.size)
    return dict(shift=float(d), sigma=float(d / err) if err > 0 else None)


def depth(f, inn, out):
    a, b = f[inn & np.isfinite(f)], f[out & np.isfinite(f)]
    if a.size < 2 or b.size < 10:
        return None, None
    m = np.median(b)
    d = 1 - np.mean(a) / m
    err = np.std(b) / m / np.sqrt(a.size)
    return float(d * 1e6), float(d / err) if err > 0 else None


def main():
    kic, T, dur_h = int(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3])
    nneigh = int(sys.argv[4]) if len(sys.argv) > 4 else 30
    dur_d = dur_h / 24.0
    q = quarter_of(T)
    me = [r for r in search(dict(ktc_kepler_id=kic, max_records=60)) if r.get('Quarter') == str(q)
          and r.get('Target Type') == 'LC']
    if not me:
        raise SystemExit('no LC dataset for that quarter')
    ts = re.search(r'-(\d+)$', me[0]['Dataset Name']).group(1)
    chan = me[0]['Channel']
    out = dict(kic=kic, t=T, dur_h=dur_h, quarter=q, channel=int(chan))
    with fits_from(lc_key(kic, ts)) as h:
        x = h[1].data
        t = np.asarray(x['TIME'], float)
        qual = np.asarray(x['SAP_QUALITY'], int)
        good = np.isfinite(t) & (qual == 0)
        inn, oo = windows(t, T, dur_d)
        out['qual_flags_in_event'] = sorted({int(v) for v in qual[np.abs(t - T) <= dur_d / 2 + 0.05] if v})
        for nm in ('PDCSAP_FLUX', 'SAP_FLUX'):
            out[nm.lower() + '_depth_ppm'], out[nm.lower() + '_depth_sigma'] = depth(
                np.asarray(x[nm], float), inn & good, oo & good)
        for nm in ('MOM_CENTR1', 'MOM_CENTR2', 'POS_CORR1', 'POS_CORR2'):
            out[nm.lower()] = shift(np.asarray(x[nm], float), inn & good, oo & good)
    with fits_from(tpf_key(kic, ts)) as h:
        tt = np.asarray(h[1].data['TIME'], float)
        fl = np.asarray(h[1].data['FLUX'], float)
        qq = np.asarray(h[1].data['QUALITY'], int)
        ap = np.asarray(h[2].data, int)
        opt = (ap & 2) > 0
        g = np.isfinite(tt) & (qq == 0)
        inn, oo = windows(tt, T, dur_d)
        A, B = fl[inn & g], fl[oo & g]
        if A.shape[0] >= 2 and B.shape[0] >= 10:
            img = np.nanmean(B, 0)
            diff = img - np.nanmean(A, 0)
            err = np.sqrt(np.nanvar(B, 0) / B.shape[0] + np.nanvar(A, 0) / A.shape[0])
            yy, xx = np.indices(img.shape)
            w_img = np.where(np.isfinite(img) & (img > 0), img, 0)
            pos = np.isfinite(diff) & (diff > 0)
            w_dif = np.where(pos, diff, 0)
            if w_dif.sum() > 0 and w_img.sum() > 0:
                cy0, cx0 = (w_img * yy).sum() / w_img.sum(), (w_img * xx).sum() / w_img.sum()
                cy1, cx1 = (w_dif * yy).sum() / w_dif.sum(), (w_dif * xx).sum() / w_dif.sum()
                off = float(np.hypot(cy1 - cy0, cx1 - cx0))
                peak = np.unravel_index(np.nanargmax(np.where(np.isfinite(diff / err), diff / err, -np.inf)),
                                        diff.shape)
                brightest = np.unravel_index(np.nanargmax(w_img), img.shape)
                out['diff_image'] = dict(
                    centroid_offset_px=round(off, 3), centroid_offset_arcsec=round(off * 3.98, 2),
                    peak_snr_pixel=[int(peak[0]), int(peak[1])], brightest_pixel=[int(brightest[0]), int(brightest[1])],
                    peak_pixel_snr=round(float((diff / err)[peak]), 2),
                    frac_dip_outside_aperture=round(float(w_dif[~opt].sum() / w_dif.sum()), 3),
                    total_dip_snr=(round(float(np.nansum(diff[opt]) / np.sqrt(np.nansum(err[opt] ** 2))), 2)
                                   if np.nansum(err[opt] ** 2) > 0 else None))
    # same-channel neighbours
    rows = search(dict(sci_channel=chan, sci_data_quarter=q, ktc_target_type='LC', max_records=3000))
    rng = np.random.default_rng(kic)
    cand = [r for r in rows if r['Kepler ID'] != str(kic)]
    rng.shuffle(cand)
    nb = []
    for r in cand[:nneigh * 2]:
        if len(nb) >= nneigh:
            break
        try:
            k2 = int(r['Kepler ID'])
            ts2 = re.search(r'-(\d+)$', r['Dataset Name']).group(1)
            with fits_from(lc_key(k2, ts2)) as h:
                x = h[1].data
                t2 = np.asarray(x['TIME'], float)
                g2 = np.isfinite(t2) & (np.asarray(x['SAP_QUALITY'], int) == 0)
                i2, o2 = windows(t2, T, dur_d)
                d, s = depth(np.asarray(x['PDCSAP_FLUX'], float), i2 & g2, o2 & g2)
                if d is not None:
                    nb.append((k2, round(d, 1), round(s, 2) if s is not None else None))
        except Exception:
            continue
    sig = [s for _, _, s in nb if s is not None]
    out['neighbours'] = dict(n=len(nb), n_dip_3sigma=int(sum(1 for s in sig if s >= 3)),
                             median_depth_ppm=float(np.median([d for _, d, _ in nb])) if nb else None)
    print(json.dumps(out, indent=1))


if __name__ == '__main__':
    main()
