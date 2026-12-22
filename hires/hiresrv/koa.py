"""Anonymous access to public HIRES data in the Keck Observatory Archive (KOA), using only the
documented public interfaces: the KOA TAP service (https://koa.ipac.caltech.edu/TAP, table
koa_hires) and the getKOA file service (nph-getKOA?filehand=...). No login; proprietary
frames are not returned by TAP for anonymous users."""
import csv, io, os, time, urllib.parse, urllib.request

TAP = 'https://koa.ipac.caltech.edu/TAP'
GETKOA = 'https://koa.ipac.caltech.edu/cgi-bin/getKOA/nph-getKOA?return_mode=json&filehand='
COLS = 'koaid,filehand,targname,date_obs,ut,elaptime,iodin,deckname,fil1name,koaimtyp,echangl,xdangl,binning,progid,sig2nois'
UA = {'User-Agent': 'hiresrv/0.1 (public KOA data access)'}


def tap_query(adql, timeout=600):
    """Asynchronous TAP query; returns list of dict rows."""
    data = urllib.parse.urlencode({'REQUEST': 'doQuery', 'LANG': 'ADQL', 'FORMAT': 'csv',
                                   'PHASE': 'RUN', 'QUERY': adql}).encode()
    req = urllib.request.Request(TAP + '/async', data=data, headers=UA)
    opener = urllib.request.build_opener(urllib.request.HTTPRedirectHandler())
    # we need the Location header of the 303 response, so do not follow redirects
    class NoRedirect(urllib.request.HTTPRedirectHandler):
        def redirect_request(self, *a, **k):
            return None
    try:
        r = urllib.request.build_opener(NoRedirect).open(req, timeout=60)
        loc = r.headers['Location']
    except urllib.error.HTTPError as e:
        loc = e.headers['Location']
    t0 = time.time()
    while time.time() - t0 < timeout:
        ph = urllib.request.urlopen(urllib.request.Request(loc + '/phase', headers=UA), timeout=60).read().decode().strip()
        if ph == 'COMPLETED':
            break
        if ph == 'ERROR':
            err = urllib.request.urlopen(urllib.request.Request(loc + '/error', headers=UA), timeout=60).read().decode()
            raise RuntimeError(err[:500])
        time.sleep(5)
    txt = urllib.request.urlopen(urllib.request.Request(loc + '/results/result', headers=UA), timeout=300).read().decode()
    return list(csv.DictReader(io.StringIO(txt)))


def _clean(rows):
    for r in rows:
        for k in list(r):
            r[k] = r[k].strip().strip('"') if isinstance(r[k], str) else r[k]
        r['koaid'] = r['koaid'].replace('.fits', '')
    return rows


def night_listing(night, cache_dir):
    """All public HIRES frames of a night (UT date YYYYMMDD), cached as CSV."""
    os.makedirs(cache_dir, exist_ok=True)
    f = os.path.join(cache_dir, f'night{night}.csv')
    if os.path.exists(f) and os.path.getsize(f) > 200:
        return _clean(list(csv.DictReader(open(f))))
    rows = tap_query(f"select {COLS} from koa_hires where koaid like 'HI.{night}%' order by koaid")
    if rows:
        with open(f, 'w', newline='') as fo:
            w = csv.DictWriter(fo, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    return _clean(rows)


def target_frames(names, cache_file=None):
    """All public frames whose TARGNAME matches any of the given names (exact)."""
    if cache_file and os.path.exists(cache_file):
        return _clean(list(csv.DictReader(open(cache_file))))
    cond = ' or '.join(f"targname='{n}'" for n in names)
    rows = tap_query(f"select {COLS} from koa_hires where ({cond}) order by koaid")
    if cache_file and rows:
        with open(cache_file, 'w', newline='') as fo:
            w = csv.DictWriter(fo, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    return _clean(rows)


def download(koaids, outdir, listing=None, retries=3):
    """Download raw lev0 frames; filehand from listing if given, else the standard path."""
    os.makedirs(outdir, exist_ok=True)
    fh = {r['koaid']: r['filehand'] for r in (listing or [])}
    for k in koaids:
        k = k.replace('.fits', '')
        dst = os.path.join(outdir, k + '.fits')
        if os.path.exists(dst) and os.path.getsize(dst) > 1e6:
            continue
        hand = fh.get(k) or f'/koadata8/HIRES/{k[3:11]}/lev0/{k}.fits'
        for a in range(retries):
            try:
                data = urllib.request.urlopen(urllib.request.Request(GETKOA + hand, headers=UA), timeout=300).read()
                if data[:6] != b'SIMPLE':
                    raise IOError('not a FITS file: ' + data[:200].decode('ascii', 'replace'))
                open(dst + '.part', 'wb').write(data)
                os.replace(dst + '.part', dst)
                break
            except Exception as e:
                if a == retries - 1:
                    raise
                time.sleep(5)
