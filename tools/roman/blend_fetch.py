"""Pull Roman L4 per-exposure source catalogs around a list of stars (blend audit).

usage: blend_fetch.py TARGETS.csv OUT_PREFIX FP_1087.json [FP_1043.json ...]
  TARGETS.csv : id,ra,dec[,...]  (degrees, any epoch; matching radius below absorbs proper motion)
  options (env): BF_R      radius in arcsec kept around each target          (default 6)
                 BF_MAXPF  max exposures per target per (program, filter)     (default 2; 0 = all)
                 BF_THREADS download threads                                 (default 8)
Writes OUT_PREFIX_src.csv   one row per (target, exposure, catalog source within R)
       OUT_PREFIX_exp.csv   one row per exposure: zeropoint and 5-sigma limiting magnitude
Catalogs come from the public AWS open-data bucket (stpubdata, no credentials, no egress fee).
"""
import sys, os, io, csv, json, urllib.request, concurrent.futures as cf
import numpy as np, pyarrow.parquet as pq
from matplotlib.path import Path

R = float(os.environ.get('BF_R', 6)); MAXPF = int(os.environ.get('BF_MAXPF', 2)); NT = int(os.environ.get('BF_THREADS', 8))
COLS = ['ra_psf', 'dec_psf', 'ra', 'dec', 'psf_flux', 'psf_flux_err', 'aper02_flux', 'kron_flux', 'kron_abmag',
        'psf_flags', 'warning_flags', 'image_flags', 'is_extended', 'sharpness', 'det_significance', 'psf_gof']

tg = list(csv.DictReader(open(sys.argv[1]))); out = sys.argv[2]
xy = np.array([[float(t['ra']), float(t['dec'])] for t in tg])
fps = []
for f in sys.argv[3:]:
    for e in json.load(open(f)):
        if len(e.get('poly', [])) == 8:
            fps.append(e)

# which exposures cover which targets (bounding box, then polygon); cap per (target, program, filter)
cover = {}
for e in fps:
    p = np.array(e['poly'], float).reshape(4, 2); lo, hi = p.min(0), p.max(0)
    m = np.where((xy[:, 0] >= lo[0]) & (xy[:, 0] <= hi[0]) & (xy[:, 1] >= lo[1]) & (xy[:, 1] <= hi[1]))[0]
    if len(m):
        for i in m[Path(p).contains_points(xy[m])]:
            cover.setdefault(int(i), []).append(e['n'])
need = {}
for i, ns in cover.items():
    seen = {}
    for n in sorted(ns):
        key = (n[2:6], n.split('_')[-2])           # program, filter
        seen[key] = seen.get(key, 0) + 1
        if MAXPF and seen[key] > MAXPF:
            continue
        need.setdefault(n, []).append(i)
print(f'{len(tg)} targets, {len(cover)} covered, {len(need)} catalogs to read', flush=True)


def one(n):
    c = n.replace('_cal.asdf', '_cat.parquet'); prog = n[2:6]
    url = f'https://stpubdata.s3.amazonaws.com/roman/public/{prog}/L4/{c}'
    for k in range(3):
        try:
            df = pq.read_table(io.BytesIO(urllib.request.urlopen(url, timeout=120).read()), columns=COLS).to_pandas()
            break
        except Exception as ex:      # transient S3/network errors: retry, then report
            err = repr(ex)
    else:
        return n, None, err
    ra = df.ra_psf.where(np.isfinite(df.ra_psf), df.ra).to_numpy(); de = df.dec_psf.where(np.isfinite(df.dec_psf), df.dec).to_numpy()
    good = (df.kron_flux > 0) & np.isfinite(df.kron_abmag)
    zp = float(np.nanmedian(df.kron_abmag[good] + 2.5 * np.log10(df.kron_flux[good]))) if good.sum() > 20 else np.nan
    snr = (df.psf_flux / df.psf_flux_err).to_numpy(); mag = zp - 2.5 * np.log10(np.clip(df.psf_flux.to_numpy(), 1e-30, None))
    sel = np.isfinite(snr) & (snr > 3) & (snr < 30) & np.isfinite(mag)
    if sel.sum() > 30:                # 5-sigma limit from the mag vs log(SNR) relation
        a, b = np.polyfit(np.log10(snr[sel]), mag[sel], 1); mlim = float(a * np.log10(5) + b)
    else:
        mlim = np.nan
    rows = []
    for i in need[n]:
        t0, d0 = xy[i]
        dE = (ra - t0) * np.cos(np.radians(d0)) * 3600; dN = (de - d0) * 3600; s = np.hypot(dE, dN)
        for j in np.where(s < R)[0]:
            r = df.iloc[j]
            rows.append(dict(id=tg[i]['id'], exp=n, prog=prog, filt=n.split('_')[-2], ra=ra[j], dec=de[j],
                             sep_kic=round(float(s[j]), 3), psf_flux=float(r.psf_flux), psf_flux_err=float(r.psf_flux_err),
                             aper02_flux=float(r.aper02_flux), mag=round(float(mag[j]), 3), psf_flags=int(r.psf_flags),
                             warning_flags=int(r.warning_flags), image_flags=int(r.image_flags), ext=int(bool(r.is_extended)),
                             sharp=float(r.sharpness), detsig=float(r.det_significance), gof=float(r.psf_gof)))
    return n, dict(exp=n, prog=prog, filt=n.split('_')[-2], zp=zp, mlim5=mlim, nsrc=len(df)), rows


fs = open(out + '_src.csv', 'w'); fe = open(out + '_exp.csv', 'w'); ws = we = None; bad = 0; done = 0
with cf.ThreadPoolExecutor(NT) as ex:
    for n, e, rows in ex.map(one, sorted(need)):
        done += 1
        if e is None:
            bad += 1; print('FAILED', n, rows[:200], flush=True); continue
        if we is None:
            we = csv.DictWriter(fe, fieldnames=list(e)); we.writeheader()
        we.writerow(e)
        for r in rows:
            if ws is None:
                ws = csv.DictWriter(fs, fieldnames=list(r)); ws.writeheader()
            ws.writerow(r)
        if done % 500 == 0:
            print(done, 'catalogs', flush=True); fs.flush(); fe.flush()
print(f'done {done}, failed {bad}')
