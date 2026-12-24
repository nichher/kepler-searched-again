import json, glob, os, collections, hashlib, datetime
W = os.path.expanduser('~/iodine-r6'); F = [f for f in glob.glob(W + '/out/**/*.done', recursive=True) + glob.glob(W + '/cache/**/*.done', recursive=True)]
print('done files', len(F)); C = collections.defaultdict(collections.Counter); old = 9e99
def walk(d, k=''):
    for a, b in d.items():
        if isinstance(b, dict): walk(b, k + a + '.')
        elif any(w in (k + a) for w in ('science', 'rules', 'sha256', 'version')) and 'raw' not in k + a: C[k + a][hashlib.sha256(json.dumps(b, sort_keys=True).encode()).hexdigest()[:10]] += 1
for f in F:
    old = min(old, os.path.getmtime(f))
    try: walk(json.load(open(f)))
    except Exception: C['not json']['x'] += 1
for k, c in sorted(C.items()): print(k, 'different values', len(c), 'most common', c.most_common(2))
A = [os.path.getmtime(f) for f in glob.glob(W + '/out/**/*', recursive=True) if os.path.isfile(f)]
for n, x in (('oldest done', old), ('oldest file in out', min(A))): print(n, datetime.datetime.fromtimestamp(x, datetime.timezone.utc).strftime('%F %T UTC'))
h = W + '/out/hashes_faint.json'; print('hashes_faint', hashlib.sha256(open(h, 'rb').read()).hexdigest())
print('size GB', round(sum(os.path.getsize(os.path.join(r, x)) for r, _, fs in os.walk(W) for x in fs) / 1e9, 2))
