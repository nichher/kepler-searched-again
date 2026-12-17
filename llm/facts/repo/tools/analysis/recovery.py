"""Compare fold results (fold/peak/tce/best lines from tools/fold_star.cu or tools/kr_search.cu) with
the DR25 TCE table. Usage: recovery.py dr25_tce.csv fold.txt [fold2.txt ...]
A TCE counts as recovered when the best detection over all durations, a detection of any search
pass (tce lines, kr_search), or any MES(period) peak of any duration with MES >= 7.1 has a period
within 0.1 % of the TCE's (also reported: matches at 2x / 0.5x / 3x / 1/3 the period only).
Prints a per-TCE table for stars in the run and totals; "pass N" = found by search pass N."""
import csv, sys, collections
tce = collections.defaultdict(list)
for r in csv.DictReader(open(sys.argv[1])):
    tce[int(r['kepid'])].append((int(r['tce_plnt_num']), float(r['tce_period']), float(r['tce_max_mult_ev']), float(r['tce_duration'])))
best, peaks, stars, passes = {}, collections.defaultdict(list), set(), collections.defaultdict(list)
for fn in sys.argv[2:]:
    for line in open(fn):
        f = line.split()
        if not f: continue
        if f[0] == 'best': best[int(f[1])] = (float(f[2]), float(f[3]), float(f[4])); stars.add(int(f[1]))
        elif f[0] == 'peak': peaks[int(f[1])].append((float(f[2]), float(f[4]), float(f[5])))
        elif f[0] == 'tce': passes[int(f[1])].append((int(f[2]), float(f[4]), float(f[5])))
        elif f[0] == 'fold' and len(f) > 4 and f[3] != 'invalid': peaks[int(f[1])].append((float(f[2]), float(f[3]), float(f[4])))
def close(p, q, tol=1e-3): return abs(p / q - 1) < tol
n = rec = rec_best = rec_harm = 0
rows = []
for k in sorted(stars):
    for (pl, P, mes, dur) in sorted(tce.get(k, [])):
        n += 1
        b = best.get(k)
        hit_best = b and close(b[2], P)
        cands = [x for x in peaks[k] if x[1] >= 7.1] + [(0, m, p) for (_, m, p) in passes[k] if m >= 7.1]
        hit_pass = [ps for (ps, m, p) in passes[k] if m >= 7.1 and close(p, P)]
        hit = hit_best or bool(hit_pass) or any(close(x[2], P) for x in cands)
        harm = (not hit) and any(close(x[2], P * m) for x in cands for m in (0.5, 2, 1 / 3, 3))
        rec += bool(hit); rec_best += bool(hit_best); rec_harm += bool(harm)
        ourP = b[2] if b else float('nan'); ourM = b[1] if b else float('nan')
        rows.append(f"{k:>9} {pl:>2} P={P:>10.5f} d MES={mes:>8.2f} dur={dur:5.2f}h | best P={ourP:>10.5f} MES={ourM:>9.2f} | {'BEST' if hit_best else (f'pass {min(hit_pass)}' if hit_pass else ('peak' if hit else ('harmonic' if harm else 'MISS')))}")
print('\n'.join(rows))
nstar_tce = sum(1 for k in stars if k in tce)
print(f"stars {len(stars)}, with DR25 TCEs {nstar_tce}; TCEs {n}: recovered {rec} ({100 * rec / max(n, 1):.1f}%), as best {rec_best}, harmonic only {rec_harm}")
