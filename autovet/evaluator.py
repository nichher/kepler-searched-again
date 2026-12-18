"""Fast evaluator: apply a verdict function to cached rows.

  from evaluator import load, score
  rows = load('dev')                       # list of dicts, metric columns parsed as vet_periodic's rescoring does
  s = score(verdict_fn, rows)              # verdict_fn(o, min_events, min_snr, cuts) sets o['pass'] (vet_periodic.verdict)

score() returns planets kept, FPs passed, inverted-control false alarms passed (+ the keys that passed / failed so
acceptance can compare per-row), and the objective
    J = kept_frac - 1.0 * fp_pass_frac - 5.0 * fa_rate - COMPLEX_PER_LINE * lines_changed.
Injection completeness comes from the stored v2.6.1 scorecard rows (the cached injection rows keep only a few output
columns, so they cannot be re-scored): it is reported, constant across candidate verdict edits.
"""
import csv, gzip, math, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
COMPLEX_PER_LINE = 0.0002          # J penalty per changed line (added + removed) against the shipped v2.6.1 section
W_FP, W_FA = 1.0, 5.0
MIN_EVENTS, MIN_SNR = 3, 7.0       # as vq7_summary.py's rescoring (--min-events 3)
TEXT_COLS = ('kic', 'fails', 'warn', 'vet_cfg', 'pass', 'set', 'label', 'koi', 'fp_ss', 'split')


def _num(r):
    o = {}
    for k, v in r.items():
        if k in TEXT_COLS: o[k] = v; continue
        try: o[k] = float(v) if v != '' else np.nan
        except ValueError: o[k] = v
    return o


def load(split, data_dir=None, locked_path=None):
    """rows of one split ('dev', 'val', or 'test' from locked_path = cache_test.csv.gz; the loop never passes it)"""
    path = locked_path or f'{data_dir or HERE + "/data"}/cache_devval.csv.gz'
    with gzip.open(path, 'rt', newline='') as f:
        return [_num(r) for r in csv.DictReader(f) if r['split'] == split]


def load_inj(split, data_dir=None, locked_path=None):
    path = locked_path or f'{data_dir or HERE + "/data"}/inj_devval.csv.gz'
    with gzip.open(path, 'rt', newline='') as f:
        return [r for r in csv.DictReader(f) if r['split'] == split]


def _passes(verdict_fn, r):
    if r.get('fails') == 'no-data' or str(r.get('fails', '')).startswith('error'):
        return 0, str(r.get('fails'))
    o = dict(r)                      # verdict annotates in place: always work on a copy
    try:
        verdict_fn(o, MIN_EVENTS, MIN_SNR, {})
    except Exception as e:           # a crashing candidate must not count as a pass
        raise RuntimeError(f'verdict raised {type(e).__name__}: {e}')
    return int(o.get('pass', 0) == 1), o.get('fails', '')


def score(verdict_fn, rows, lines_changed=0, inj_rows=None):
    n = {'CONFIRMED': 0, 'FP': 0, 'INV': 0}; kept = {'CONFIRMED': [], 'FP': [], 'INV': []}; failed = {'CONFIRMED': [], 'FP': [], 'INV': []}
    fails = []
    for i, r in enumerate(rows):
        p, fs = _passes(verdict_fn, r); fails.append(fs)
        n[r['label']] += 1; (kept if p else failed)[r['label']].append(i)
    kf = len(kept['CONFIRMED']) / max(1, n['CONFIRMED']); ff = len(kept['FP']) / max(1, n['FP']); fr = len(kept['INV']) / max(1, n['INV'])
    j_raw = kf - W_FP * ff - W_FA * fr
    out = dict(n_conf=n['CONFIRMED'], n_fp=n['FP'], n_inv=n['INV'], planets_kept=len(kept['CONFIRMED']), fp_passed=len(kept['FP']),
               fa_passed=len(kept['INV']), kept_frac=kf, fp_pass_frac=ff, fa_rate=fr, J_raw=j_raw, lines_changed=lines_changed, fails=fails,
               J=j_raw - COMPLEX_PER_LINE * lines_changed, kept_idx=kept, failed_idx=failed)
    if inj_rows is not None:
        out.update(injection(inj_rows))
    return out


def injection(inj_rows):
    on = [r for r in inj_rows if r['kind'] == 'on' and r['outcome'] != 'setup-error']
    off = [r for r in inj_rows if r['kind'] == 'off' and r['outcome'] != 'setup-error']
    return dict(inj_completeness=sum(r['outcome'] in ('pass', 'pass-with-warning') for r in on) / max(1, len(on)),
                inj_blend_missed=sum(r['outcome'] == 'pass' for r in off), inj_n_on=len(on), inj_n_off=len(off), inj_note='stored v2.6.1 outcomes, not re-scored')


def fmt(s):
    return (f"kept {s['planets_kept']}/{s['n_conf']} ({s['kept_frac']:.3f}) FPpass {s['fp_passed']}/{s['n_fp']} ({s['fp_pass_frac']:.3f}) "
            f"FA {s['fa_passed']}/{s['n_inv']} ({s['fa_rate']:.4f}) J {s['J']:.4f}")


if __name__ == '__main__':
    import sys, time, importlib.util
    path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, '..', 'tools', 'analysis', 'vet_periodic.py')
    sys.path.insert(0, os.path.dirname(os.path.abspath(path)))
    spec = importlib.util.spec_from_file_location('vp_cand', path); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    for sp in ('dev', 'val'):
        t = time.time(); rows = load(sp); s = score(m.verdict, rows, inj_rows=load_inj(sp)); print(sp, fmt(s), f'inj_compl {s["inj_completeness"]:.3f} {time.time() - t:.1f}s')
