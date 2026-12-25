#!/usr/bin/env python3
"""Compare our grids with the ones the Vesuvius team published for the same prediction.

    python3 check_published.py OUR_GRIDS PHerc0332/.../NAME.normal-grids

Every .grid file in OUR_GRIDS is compared by MD5 with the one in the public bucket (its ETag),
so nothing has to be downloaded. Exit code 0 only when all are identical and none is missing.
"""
import hashlib, re, sys, urllib.parse, urllib.request
from pathlib import Path

BUCKET = 'https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/'
ours, theirs = Path(sys.argv[1]), sys.argv[2].strip('/')
bad = checked = 0
for direction in ('xy', 'xz', 'yz'):
    grids = sorted((ours / direction).glob('*.grid'))
    if not grids:
        continue
    published, token = {}, None
    while True:
        query = {'list-type': 2, 'prefix': f'{theirs}/{direction}/'} | ({'continuation-token': token} if token else {})
        text = urllib.request.urlopen(BUCKET + '?' + urllib.parse.urlencode(query), timeout=60).read().decode()
        for item in re.findall(r'<Contents>(.*?)</Contents>', text, re.S):
            key, tag = (re.search(f'<{t}>(.*?)</{t}>', item).group(1) for t in ('Key', 'ETag'))
            published[key.rsplit('/', 1)[1]] = tag.replace('&quot;', '').strip('"')
        found = re.search(r'<NextContinuationToken>([^<]+)<', text)
        if not found:
            break
        token = found.group(1)
    same, wrong = 0, []
    for path in grids:
        if published.get(path.name) == hashlib.md5(path.read_bytes()).hexdigest():
            same += 1
        else:
            wrong.append(path.name + ('' if path.name in published else ' (not published)'))
    checked += len(grids); bad += len(wrong)
    print(f'{direction}: {same} of {len(grids)} identical to the published grids, {len(published)} published',
          *(['DIFFERENT:', *wrong[:10]] if wrong else []))
print(f'{checked - bad} identical, {bad} different')
sys.exit(1 if bad or not checked else 0)
