import csv, glob, math, collections
truth = {}
for r in csv.DictReader(open('data/revet/heldout/heldout_all.csv')):
    truth[(int(r['kic']), round(float(r['period_d']), 6))] = r['disposition']
def wilson(k, n, z=1.96):
    if not n: return float('nan'), float('nan')
    p = k / n; d = 1 + z * z / n; c = (p + z * z / (2 * n)) / d; h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return c - h, c + h
exp = collections.Counter(truth.values())
out = {}
for v in ('v23', 'v24'):
    rows = [r for f in sorted(glob.glob(f'all/{v}/shard*/metrics.csv')) for r in csv.DictReader(open(f))]
    res = {}
    for r in rows:
        key = (int(r['kic']), round(float(r['period_d']), 6))
        if key in truth: res[key] = r
    out[v] = res
    for disp in ('CONFIRMED', 'FALSE POSITIVE'):
        keys = [k for k, d in truth.items() if d == disp]
        got = [res[k] for k in keys if k in res]
        p = sum(r.get('pass') == '1' for r in got)
        err = sum(str(r.get('fails', '')).startswith('error') for r in got)
        lo, hi = wilson(p, len(keys))
        print(f'{v} {disp}: {p} pass of {len(keys)} expected ({len(got)} vetted, {err} errors, {len(keys) - len(got)} missing) '
              f'= {p / len(keys):.3f} [{lo:.3f}, {hi:.3f}]')
        fc = collections.Counter(x for r in got if r.get('pass') != '1' for x in str(r.get('fails', '')).split())
        print(f'   {v} {disp} fail reasons: ' + ', '.join(f'{k}={n}' for k, n in fc.most_common(10)))
for disp in ('CONFIRMED', 'FALSE POSITIVE'):
    keys = [k for k, d in truth.items() if d == disp and k in out['v23'] and k in out['v24']]
    a = sum(out['v23'][k].get('pass') == '1' and out['v24'][k].get('pass') != '1' for k in keys)
    b = sum(out['v23'][k].get('pass') != '1' and out['v24'][k].get('pass') == '1' for k in keys)
    print(f'{disp}: v2.3 pass -> v2.4 fail {a}; v2.3 fail -> v2.4 pass {b}')
    for k in keys:
        if (out['v23'][k].get('pass') == '1') != (out['v24'][k].get('pass') == '1'):
            print(f'   {k[0]} {k[1]} v23={out["v23"][k].get("pass")} v24={out["v24"][k].get("pass")} v24 fails={out["v24"][k].get("fails")} warn={out["v24"][k].get("warn")}')
