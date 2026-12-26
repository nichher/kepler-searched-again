"""fetch.py SCROLL DEST   public prediction (whole level 0) -> DEST/v.zarr; published normal grids, when there are some -> DEST/g; then random seeds -> DEST/seeds.json"""
import concurrent.futures as cf, json, re, sys, time, urllib.parse, urllib.request
from pathlib import Path
B = 'https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/'; S = '/representations/predictions/surfaces/'
KEY = {'PHerc0332': 'PHerc0332' + S + '20251211183505-surface-20260413222639-surface-m7-L2-th0.2', 'PHercParis4': 'PHercParis4' + S + '20260411134726-surface-20260413222639-surface-m7-L2-th0.2'}
def ls(prefix):
    t = None
    while True:
        q = {'list-type': 2, 'max-keys': 1000, 'prefix': prefix}
        if t: q['continuation-token'] = t
        x = urllib.request.urlopen(B + '?' + urllib.parse.urlencode(q), timeout=60).read().decode()
        yield from ((k, int(s)) for k, s in re.findall(r'<Key>([^<]+)</Key>.*?<Size>(\d+)</Size>', x, re.S))
        m = re.search(r'<NextContinuationToken>([^<]+)<', x)
        if not m: return
        t = m.group(1)
def get(it):
    k, s, p = it
    if p.exists() and (s is None or p.stat().st_size == s): return 0
    p.parent.mkdir(parents=True, exist_ok=True)
    for a in range(8):
        try:
            d = urllib.request.urlopen(B + urllib.parse.quote(k), timeout=60).read()
            if s is None or len(d) == s: p.write_bytes(d); return len(d)
        except OSError: pass
        time.sleep(1.5 ** a)
    raise RuntimeError(k)
def main(scroll, dest):
    key, dest = KEY[scroll], Path(dest); t = time.time()
    L = [(k, s, dest / 'v.zarr' / k[len(key) + 6:]) for k, s in ls(key + '.zarr/0/')]
    L += [(f'{key}.zarr/{n}', None, dest / 'v.zarr' / n) for n in ('.zattrs', '.zgroup', *(f'{l}/.zarray' for l in range(1, 6)))]
    if scroll == 'PHerc0332': L += [(k, s, dest / 'g' / k[len(key) + 14:]) for k, s in ls(key + '.normal-grids/') if '_img/' not in k]
    with cf.ThreadPoolExecutor(64) as ex: n = sum(ex.map(get, L))
    print(len(L), 'files %.2f GB %.0f s' % (n / 1e9, time.time() - t))
main(*sys.argv[1:3])
