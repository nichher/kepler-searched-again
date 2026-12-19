"""join.py IN.csv METRICS.csv OUT.csv TAG...: metrics rows (same order as IN) + the input's search columns, prefixed s_;
writes OUT.csv. TAG k=v columns are added (stage, set, mode, sib)."""
import csv, os, sys
inp, met, out = sys.argv[1:4]; tags = dict(t.split('=', 1) for t in sys.argv[4:])
a = list(csv.DictReader(open(inp))); b = list(csv.DictReader(open(met))) if os.path.exists(met) else []
if len(a) != len(b): sys.exit(f'row count {len(a)} != {len(b)}')
rows = []
for x, y in zip(a, b):
    if str(x['kic']) != str(y['kic']): sys.exit('order mismatch')
    r = dict(tags); r.update({'s_' + k: v for k, v in x.items()}); r.update(y); rows.append(r)
keys = []
for r in rows: keys += [k for k in r if k not in keys]
with open(out, 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=keys or ['kic'], restval=''); w.writeheader(); w.writerows(rows)
print(len(rows), sum(r.get('pass') == '1' for r in rows), sum(r.get('fails', '').startswith('error') for r in rows))
