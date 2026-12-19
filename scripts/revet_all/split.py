"""split.py ROWS.csv SIBS.csv OUTDIR NPARTS [kbonus]: ROWS -> OUTDIR/in{j}.csv (round robin by star) with a 'pass' column
(the search pass; batch_candidates.py calls it pass_) and a row id 'rid'; OUTDIR/nosib{j}.csv = the rows that have
siblings (vet_periodic.sibling_others non-empty), for the comparison run without --siblings."""
import csv, os, sys, zlib
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools', 'analysis'))
import vet_periodic as vp
src, sibf, o, n = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
rows = list(csv.DictReader(open(src)))
sib = vp.load_siblings(sibf)
fn = list(rows[0].keys()) if rows else ['kic']
if 'pass' not in fn: fn.append('pass')
fn.append('rid')
parts = [[] for _ in range(n)]; ns = [[] for _ in range(n)]
for i, r in enumerate(rows):
    if 'pass' not in r or r['pass'] in (None, ''): r['pass'] = r.get('pass_', '')
    r['rid'] = i
    j = zlib.crc32(str(r['kic']).encode()) % n
    parts[j].append(r)
    if vp.sibling_others(sib, r): ns[j].append(r)
for j in range(n):
    for nm, rr in (('in', parts[j]), ('nosib', ns[j])):
        w = csv.DictWriter(open(f'{o}/{nm}{j}.csv', 'w', newline=''), fieldnames=fn); w.writeheader(); w.writerows(rr)
print(len(rows), sum(map(len, ns)))
