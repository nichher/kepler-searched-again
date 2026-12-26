#!/usr/bin/env python3
"""Download level 0 of a published prediction (public bucket, no login). Resumes.

    python3 fetch_volume.py PHerc0332/representations/.../NAME.zarr DEST.zarr [workers]
"""
import concurrent.futures as cf, json, re, sys, time, urllib.parse, urllib.request
from pathlib import Path

BUCKET = 'https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/'


def listing(prefix):
    token = None
    while True:
        query = {'list-type': 2, 'max-keys': 1000, 'prefix': prefix}
        if token:
            query['continuation-token'] = token
        text = urllib.request.urlopen(BUCKET + '?' + urllib.parse.urlencode(query), timeout=60).read().decode()
        yield from ((k, int(s)) for k, s in re.findall(r'<Key>([^<]+)</Key>.*?<Size>(\d+)</Size>', text, re.S))
        found = re.search(r'<NextContinuationToken>([^<]+)<', text)
        if not found:
            return
        token = found.group(1)


def main():
    source, dest = sys.argv[1].strip('/'), Path(sys.argv[2])
    workers = int(sys.argv[3]) if len(sys.argv) > 3 else 64

    def get(item):
        key, size = item
        path = dest / key[len(source) + 1:]
        if path.exists() and (size is None or path.stat().st_size == size):
            return 0
        path.parent.mkdir(parents=True, exist_ok=True)
        for attempt in range(6):
            try:
                data = urllib.request.urlopen(BUCKET + key, timeout=60).read()
                if size is None or len(data) == size:
                    part = path.with_name(path.name + '.part')
                    part.write_bytes(data)
                    part.rename(path)
                    return len(data)
            except OSError:
                pass
            time.sleep(2 ** attempt)
        raise RuntimeError(f'could not download {key}')

    start = time.time()
    keys = list(listing(source + '/0/')) + [(f'{source}/{n}', None) for n in ('.zattrs', '.zgroup')]
    # .zattrs names all levels, and the tracer stops when one of them has no .zarray
    levels = json.loads(urllib.request.urlopen(f'{BUCKET}{source}/.zattrs', timeout=60).read())['multiscales'][0]['datasets']
    keys += [(f"{source}/{d['path']}/.zarray", None) for d in levels if d['path'] != '0']
    with cf.ThreadPoolExecutor(workers) as pool:
        total = sum(pool.map(get, keys))
    print(f'{len(keys)} files, {total / 1e9:.2f} GB new, {time.time() - start:.0f} s -> {dest}')


if __name__ == '__main__':
    main()
