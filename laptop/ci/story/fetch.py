"""fetch.py PREFIX DEST        every file below PREFIX of the public bucket, no login"""
import concurrent.futures as cf, sys, urllib.request
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from fetch_volume import BUCKET, listing

source, dest = sys.argv[1].strip('/'), Path(sys.argv[2])


def get(item):
    path = dest / item[0][len(source) + 1:]
    path.parent.mkdir(parents=True, exist_ok=True)
    for attempt in range(6):
        try:
            data = urllib.request.urlopen(BUCKET + item[0], timeout=60).read()
            if len(data) == item[1]: return path.write_bytes(data)
        except OSError: pass
    raise RuntimeError(item[0])


with cf.ThreadPoolExecutor(64) as pool: sizes = list(pool.map(get, listing(source + '/')))
print(len(sizes), 'files', sum(sizes) / 1e9, 'GB')
