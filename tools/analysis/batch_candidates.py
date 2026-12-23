"""candidates.csv of one result batch, for vetting while the search still runs (scripts/vet_live.sh).

Usage: batch_candidates.py UNPACKED_DIR --tce dr25_tce.csv --koi dr25_koi.csv [--passes 6] --out candidates.csv
UNPACKED_DIR is tools/analysis/unpack_results.sh's output for a stage dir holding just that batch.
The rows are those of pilot_report.py section 6 (same columns, same rules) for the stars of the batch:
this is a copy of that loop without the rest of the report (recovery, figures, cost), which needs the
whole stage. If pilot_report.py's candidate rules change, change them here too; tests/py/test_batch_candidates.py
checks both give the same rows."""
import argparse, csv, math, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import kr_common as kc

ap = argparse.ArgumentParser()
ap.add_argument('unpacked'); ap.add_argument('--tce', required=True); ap.add_argument('--koi', required=True)
ap.add_argument('--passes', type=int, default=6); ap.add_argument('--out', required=True)
a = ap.parse_args()
status, lines = kc.read_results([a.unpacked])
stars = list(status); sset = set(stars)
tces = kc.read_catalog(a.tce, 'tce', sset); kois = kc.read_catalog(a.koi, 'koi', sset)
cands = []
for k in stars:
    if status[k][0] != 'ok': continue
    known = tces.get(k, []) + kois.get(k, [])
    span = kc.lazy_span(k)                                   # v2.6.5: coverage over the quarters this star has
    for d in kc.passes(lines.get(k, []), a.passes):
        if not d['det']: continue
        if any(kc.match(t, d, span) for t in known): continue      # a known TCE/KOI, its harmonic or a secondary eclipse
        robust = d['nev'] >= 3 and d['mes_wo'] >= 7.1 and (math.isnan(d['mes_unmasked']) or d['mes_unmasked'] >= 7.1)
        cands.append(dict(kic=k, pass_=d['ps'], period_d=d['P'], epoch_mjd=d['E'], duration_h=d['dur'], mes=d['mes'], events=d['nev'],
                          max_ses=d['sesmax'], mes_without_max=d['mes_wo'], mes_unmasked=d['mes_unmasked'], robust=int(robust),
                          star_has_dr25=int(k in tces)))
cands.sort(key=lambda c: (-c['robust'], -c['mes']))
# header always written in full, so an empty batch still gives a CSV that vet_periodic.py and the summary can read
cols = ['kic', 'pass_', 'period_d', 'epoch_mjd', 'duration_h', 'mes', 'events', 'max_ses', 'mes_without_max',
        'mes_unmasked', 'robust', 'star_has_dr25']
with open(a.out, 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=cols); w.writeheader(); w.writerows(cands)
print(f'{len(stars)} stars, {len(cands)} candidates, {sum(c["robust"] for c in cands)} robust', file=sys.stderr)
