"""False-alarm rate from inverted / season-scrambled runs, and a survey-wide (look-elsewhere) threshold.

Usage: false_alarm.py --run LABEL=results/STAGE[,results/STAGE2...] [--run ...] --survey 169938
                      [--passes 6] [--cands kic:mes,...] [--vet LABEL=DIR ...] --out DIR
--vet LABEL=DIR: vet_periodic results for that run (branch vet-live out/<stage>/, every *.csv below DIR). Then
only detections that the vetter passed (pass == 1, matched on KIC and period) count as false alarms: the same
bar a real signal has to clear before it is listed as a candidate.
Each run's result batches are unpacked (unpack_results.sh). A false alarm is a detection the search acted on
(det) that passes the same simple robustness flags as candidates (>= 3 events, MES >= 7.1 without the largest
event and without earlier masks): in an inverted or scrambled light curve no real transit should line up,
so every such detection is noise, systematics or (inverted only) a brightening.
Reports, per run and combined: counts and rate per searched star above MES thresholds, the expected number
across the survey, and the MES at which the survey expects 1 false alarm (exponential fit to the tail
N(> x) for x in [7.1, 12], or the empirical count where the tail still has data)."""
import argparse, math, os, subprocess, sys, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import kr_common as kc

THR = [7.1, 7.5, 8.0, 8.5, 9.0, 10.0, 12.0, 15.0, 20.0]


def robust(d):
    return (d['det'] and d['nev'] >= 3 and d['mes_wo'] >= 7.1
            and (math.isnan(d['mes_unmasked']) or d['mes_unmasked'] >= 7.1))


def run_mes(dirs, out, passes):
    uns = []
    for i, sd in enumerate(dirs):
        u = f'{out}/{os.path.basename(os.path.normpath(sd))}_{i}'
        subprocess.run(['bash', os.path.join(os.path.dirname(os.path.abspath(__file__)), 'unpack_results.sh'), sd, u],
                       check=True, stdout=subprocess.DEVNULL)
        uns.append(u)
    status, lines = kc.read_results(uns)
    ok = [k for k in status if status[k][0] == 'ok']
    mes = []                                   # one entry per robust detection: (kic, mes, P)
    for k in ok:
        for d in kc.passes(lines.get(k, []), passes):
            if robust(d):
                mes.append((k, d['mes'], d['P']))
    return len(ok), mes


def vetted(dirs):
    """{kic: [periods passed]} and the number of vetted rows, from vet_periodic CSVs below each dir"""
    import csv, glob
    ok, rows = collections.defaultdict(list), 0
    for d in dirs.split(','):
        for f in glob.glob(os.path.join(d, '**', '*.csv'), recursive=True):
            for r in csv.DictReader(open(f)):
                rows += 1
                if r.get('pass') == '1':
                    ok[int(r['kic'])].append(float(r['period_d']))
    return ok, rows


def keep_vetted(mes, ok):
    return [(k, m, p) for k, m, p in mes if any(abs(p - q) <= 1e-5 * q for q in ok.get(int(k), []))]


def fit_tail(vals, n, lo=7.1, hi=12.0):
    """least squares of ln N(>x) on x for x in a grid within [lo, hi] where N >= 3: returns (a, b), N = exp(a + b x)"""
    xs, ys = [], []
    x = lo
    while x <= hi + 1e-9:
        c = sum(v >= x for v in vals)
        if c >= 3: xs.append(x); ys.append(math.log(c))
        x += 0.25
    if len(xs) < 3: return None
    mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
    b = sum((a - mx) * (c - my) for a, c in zip(xs, ys)) / sum((a - mx) ** 2 for a in xs)
    return my - b * mx, b


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--run', action='append', required=True)
    ap.add_argument('--survey', type=int, default=169938); ap.add_argument('--passes', type=int, default=6)
    ap.add_argument('--cands', default=''); ap.add_argument('--out', required=True)
    ap.add_argument('--vet', action='append', default=[])
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    allv, alln, R = [], 0, []
    for spec in a.run:
        label, dirs = spec.split('=', 1)
        n, mes = run_mes(dirs.split(','), a.out, a.passes)
        vd = dict(v.split('=', 1) for v in a.vet).get(label)
        if vd:
            ok, nrows = vetted(vd)
            print(f'{label}: {len(mes)} robust detections, {nrows} vetted rows, {sum(map(len, ok.values()))} passed the vetter')
            mes = keep_vetted(mes, ok)
            print(f'{label}: {len(mes)} robust detections passed the vetter, on {len({k for k, _, _ in mes})} of {n} stars')
        vals = [m for _, m, _ in mes]
        allv += vals; alln += n
        with open(f'{a.out}/{label}_detections.csv', 'w') as fh:
            fh.write('kic,mes,period_d\n' + ''.join(f'{k},{m:.3f},{p:.6f}\n' for k, m, p in sorted(mes, key=lambda r: -r[1])))
        R.append((label, n, vals))
    R.append(('combined', alln, allv))
    print(f'survey size {a.survey:,} stars; robust detections per run (MES >= threshold):')
    print('run'.ljust(12) + 'stars'.rjust(8) + ''.join(f'{t:>8g}' for t in THR))
    for label, n, vals in R:
        print(label.ljust(12) + f'{n:8d}' + ''.join(f'{sum(v >= t for v in vals):8d}' for t in THR))
    label, n, vals = R[-1]
    print('\nexpected false alarms across the survey (combined rate x survey):')
    print(''.join(f'{t:>8g}' for t in THR)); print(''.join(f'{sum(v >= t for v in vals) / max(n, 1) * a.survey:8.1f}' for t in THR))
    f = fit_tail(vals, n)
    thr1 = None
    if f:
        A, B = f
        # survey count at x: exp(A + B x) * survey / n = 1  ->  x = (ln(n / survey) - A) / B
        if B < 0:
            thr1 = (math.log(n / a.survey) - A) / B
        print(f'\ntail fit N(>x) = exp({A:.2f} {B:+.3f} x) over {n:,} stars; survey expects 1 false alarm at MES {thr1:.2f}'
              if thr1 else '\ntail fit not decreasing')
    else:
        print('\ntoo few detections for a tail fit')
    emp = next((t for t in [x / 4 for x in range(28, 161)] if sum(v >= t for v in vals) / max(n, 1) * a.survey < 1), None)
    if emp: print(f'empirical: survey count below 1 from MES {emp:.2f} (limited by {n:,} stars: one detection = '
                  f'{a.survey / max(n, 1):.1f} survey false alarms)')
    if a.cands:
        print('\ncandidates against the survey-wide threshold:')
        for c in a.cands.split(','):
            k, m = c.split(':'); m = float(m)
            ref = thr1 or emp
            print(f'  KIC {k}: MES {m:.2f} -> ' + ('above' if ref and m >= ref else 'below') + f' {ref:.2f}' if ref else '')


if __name__ == '__main__':
    main()
