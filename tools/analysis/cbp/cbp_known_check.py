"""Regression gate for the published Kepler circumbinary planets (CBPs).

For every system in KNOWN.txt (kic name planet_period_d):
  * events pass the same selector as the candidate list (cbp_select.clean_event) and, to count, the same
    duration-binned threshold (THR.json from cbp_group.py);
  * systems with published transit times (TRANSITS.csv, data/cbp/known_cbp_transits.csv): a published transit
    is matched when a clean dip lies within max(0.3 d, duration/2) of it. 'hit' counts matches above the
    threshold, 'sub' matches at SNR >= 7 below it;
  * Kepler-16, -34 and -35 have no open per-transit table: there a dip counts as 'hit' when it is above the
    threshold and pairs with another such dip at a spacing within 12 % x sqrt(n) of n x the published planet
    period (ref = 'period' in the output; weaker than a time match);
  * physics transit trains (cbp_phys.py rows kind pdip; v3): when THR.json holds 'phys_thr' (per planet-period
    bin, cbp_physgroup.py), 'phys' = 1 when a dip train above its bin's threshold matches >= 2 published transits
    (cbp_physgroup.recovered); EXPECT's optional min_phys column (0/1) is then gated too;
  * QATS strings (v3): with STRINGS.csv (cbp_qats.py OUT_strings.csv) and 'string_S' in THR.json, 'str' = 1 when
    the system's dip string has S >= string_S and (systems with published times) contains >= 2 published transits
    (within 0.5 d); EXPECT's optional min_str column (0/1) is gated too;
  * EXPECT.csv (kic,name,min_hit,min_any[,min_phys][,min_str]) holds per system the minimum 'hit' and the minimum 'hit + sub'
    (matched at SNR >= 7, the sub-threshold recoveries that QATS grouping builds on); any system below either,
    or any system in EXPECT missing from the events (not searched), is a FAILURE and the exit status is 1.
    A system expected at 0/0 (too shallow for single events) cannot fail, and the output says so.
Usage: cbp_known_check.py EVENTS.csv KNOWN.txt THR.json TRANSITS.csv EXPECT.csv [OUT.txt [STRINGS.csv]]
OUT.txt gets the same table (system-level only: published systems, no candidate stars)."""
import csv, sys, collections, math
import importlib.util as _ilu, os as _os
_sp = _ilu.spec_from_file_location('cbp_select', _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), 'cbp_select.py'))
SEL = _ilu.module_from_spec(_sp); _sp.loader.exec_module(SEL)   # shared event selector (python -I: no sys.path entry)
_sp2 = _ilu.spec_from_file_location('cbp_physgroup', _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), 'cbp_physgroup.py'))
PG = _ilu.module_from_spec(_sp2); _sp2.loader.exec_module(PG)  # physics transit-train matching

SUB_SNR = 7.0


def read_csv(path):
    return list(csv.DictReader(l for l in open(path) if not l.startswith('#')))


def check(events, known, thr_of, transits, expect, phys_thr=None, expect_phys=None, strings=None, string_S=None,
          expect_str=None):
    """events: list of event dicts; known: {kic: (name, Pp)}; transits: {kic: [(t_bkjd, dur_h, planet)]};
    expect: {kic: (min_hit, min_any)}. Returns (rows, failures)."""
    by = collections.defaultdict(list)
    searched = set()
    for e in events:
        searched.add(e['kic'])
        if e['kind'] == 'dip' and SEL.clean_event(e):
            by[e['kic']].append(e)
    rows, fails = [], []
    for kic, (name, pp) in known.items():
        dips = by.get(kic, [])
        T = transits.get(kic, [])
        if T:
            ref = 'times'
            hit = sub = 0
            for t, dh, _pl in T:
                near = [d for d in dips if abs(float(d['t']) - t) <= max(0.3, dh / 48.0)]
                if any(SEL.above(d, thr_of) for d in near):
                    hit += 1
                elif any(float(d['snr']) >= SUB_SNR for d in near):
                    sub += 1
            npub = len(T)
        else:
            ref = 'period'

            def paired(ts):
                ts = sorted(ts)
                out = set()
                for i in range(len(ts)):
                    for j in range(i + 1, len(ts)):
                        n = round((ts[j] - ts[i]) / pp)
                        if n >= 1 and abs(ts[j] - ts[i] - n * pp) <= 0.12 * pp * math.sqrt(n):
                            out.update((ts[i], ts[j]))
                return out
            hit = len(paired([float(d['t']) for d in dips if SEL.above(d, thr_of)]))
            sub = max(0, len(paired([float(d['t']) for d in dips if float(d['snr']) >= SUB_SNR])) - hit)
            npub = None
        need, need_any = expect.get(kic, (None, None))
        status = 'ok'
        if kic not in searched:
            status = 'NOT SEARCHED'
        elif need is not None and hit < need:
            status = f'LOST (hit expected >= {need})'
        elif need_any is not None and hit + sub < need_any:
            status = f'LOST (hit+sub expected >= {need_any})'
        elif need == 0 and need_any == 0:
            status = 'ok (nothing expected: too shallow for single events)'
        if need is not None and status.startswith(('LOST', 'NOT')):
            fails.append(name)
        phys = None
        if phys_thr is not None and T:
            tr = [PG.parse(e) for e in events if e['kic'] == kic and e['kind'] == 'pdip']
            key = PG.recovered(tr, phys_thr, [(t, dh) for t, dh, _ in T])[2]
            phys = int(bool(key and key[0]))
            np_ = (expect_phys or {}).get(kic, 0)
            if np_ and phys < np_ and not status.startswith(('LOST', 'NOT')):
                status = 'LOST (physics train expected)'
                fails.append(name)
        stri = None
        if strings is not None and string_S is not None:
            r = strings.get(kic)
            stri = 0
            if r and r['S'] and float(r['S']) >= string_S:
                ts = [float(v) for v in r['times'].split(';') if v]
                stri = int(not T or sum(1 for t, _, _ in T if any(abs(t - u) <= 0.5 for u in ts)) >= 2)
            ns = (expect_str or {}).get(kic, 0)
            if ns and stri < ns and not status.startswith(('LOST', 'NOT')):
                status = 'LOST (QATS string expected)'
                fails.append(name)
        rows.append(dict(name=name, kic=kic, ref=ref, published=npub, hit=hit, sub=sub, phys=phys, stri=stri,
                         expect=None if need is None else f'{need}/{need_any}',
                         best_snr=max((float(d['snr']) for d in dips), default=0.0), status=status))
    return rows, fails


def main(argv):
    ev_f, known_f, thr_f, tr_f, exp_f = argv[1:6]
    out_f = argv[6] if len(argv) > 6 else None
    known = {}
    for line in open(known_f):
        if line.strip() and not line.startswith('#'):
            k, name, pp = line.split()[:3]
            known[k] = (name, float(pp))
    transits = collections.defaultdict(list)
    for r in read_csv(tr_f):
        transits[r['kic']].append((float(r['t_bkjd']), float(r['dur_h']), r['planet']))
    expect = {r['kic']: (int(r['min_hit']), int(r.get('min_any') or 0)) for r in read_csv(exp_f)}
    expect_phys = {r['kic']: int(r.get('min_phys') or 0) for r in read_csv(exp_f)}
    expect_str = {r['kic']: int(r.get('min_str') or 0) for r in read_csv(exp_f)}
    st_f = argv[7] if len(argv) > 7 else None
    strings = {r['kic']: r for r in csv.DictReader(open(st_f)) if r['kind'] == 'dip'} if st_f else None
    import json
    tj = json.load(open(thr_f)) if thr_f.endswith('.json') else {}
    phys_thr = tj.get('phys_thr')
    rows, fails = check(list(csv.DictReader(open(ev_f))), known, SEL.thresholds(thr_f), transits, expect,
                        phys_thr, expect_phys, strings, tj.get('string_S'), expect_str)
    lines = [f'known CBP check: thresholds {thr_f}; hit = matched above threshold, sub = matched at SNR >= {SUB_SNR:g} only']
    lines.append(f"{'system':12s} {'ref':6s} {'pub':>4s} {'hit':>4s} {'sub':>4s} {'phys':>4s} {'str':>4s} {'expect':>7s} {'best_snr':>8s}  status")
    for r in rows:
        lines.append(f"{r['name']:12s} {r['ref']:6s} {str(r['published'] if r['published'] is not None else '-'):>4s} "
                     f"{r['hit']:4d} {r['sub']:4d} {'-' if r['phys'] is None else r['phys']:>4} {'-' if r['stri'] is None else r['stri']:>4} {str(r['expect'] if r['expect'] is not None else '-'):>7s} "
                     f"{r['best_snr']:8.1f}  {r['status']}")
    lines.append('RESULT: ' + ('FAIL: ' + ', '.join(fails) if fails else 'PASS'))
    print('\n'.join(lines))
    if out_f:
        open(out_f, 'w').write('\n'.join(lines) + '\n')
    return 1 if fails else 0


if __name__ == '__main__':
    sys.exit(main(sys.argv))
