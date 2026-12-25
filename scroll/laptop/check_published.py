#!/usr/bin/env python3
"""Compare some of our grids with the ones the Vesuvius team published for the same prediction.

    python3 check_published.py OUR_GRIDS PHerc0332/.../NAME.normal-grids [count per direction]
"""
import sys, urllib.error, urllib.request
from pathlib import Path

BUCKET = 'https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/'
ours, theirs = Path(sys.argv[1]), sys.argv[2].strip('/')
count = int(sys.argv[3]) if len(sys.argv) > 3 else 20
same = different = 0
for direction in ('xy', 'xz', 'yz'):
    grids = sorted((ours / direction).glob('*.grid'))
    for path in grids[len(grids) // (2 * count)::max(1, len(grids) // count)]:
        try:
            data = urllib.request.urlopen(f'{BUCKET}{theirs}/{direction}/{path.name}', timeout=60).read()
        except urllib.error.HTTPError as error:
            print(direction, path.name, 'not published:', error.code)
            continue
        if data == path.read_bytes():
            same += 1
        else:
            different += 1
            print(direction, path.name, 'differs:', len(data), 'bytes published,', path.stat().st_size, 'ours')
print(f'{same} identical to the published grids, {different} different')
