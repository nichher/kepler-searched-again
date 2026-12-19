#!/usr/bin/env python3
"""Detection flags for combined-pass results (scripts/combined_star.sh summaries); flags only, the search is unchanged.
Reason: KIC 7059987 (K giant, logg 1.9, Q0-Q1 only, 45 d) gave a false MES 17 at 4.93 d from two correlated dips.
Per detected TCE (summary "flag" lines): carried12 = MES carried by 1-2 events (events <= 2, or MES without the largest
event below threshold, or the largest event >= half the MES sum, f1 >= 0.5). Per star: giant_short = logg < 3.5
(DR25 stellar table) and a data baseline under 2 quarters (< 186 d, summary "data ... baseline_d"); also quarters < 2.
Usage: flags.py STELLAR_CSV(kepid,logg,...) DIR [DIR ...] > flags.csv   (DIR searched for stars/<kic>.txt summaries)"""
import csv, os, re, sys


def main(stellar, dirs):
    logg = {}
    for r in csv.DictReader(open(stellar)):
        try:
            logg[int(r['kepid'])] = float(r['logg'])
        except (ValueError, KeyError):
            pass
    w = csv.writer(sys.stdout)
    w.writerow(['kic', 'result', 'pass', 'dur_h', 'period_d', 'mes', 'events', 'f1', 'carried12', 'logg', 'quarters',
                'baseline_d', 'giant_short', 'any_flag'])
    for d in dirs:
        for root, _, fs in os.walk(d):
            if os.path.basename(root) != 'stars' or os.path.basename(os.path.dirname(root)).startswith('p_'):
                continue
            for f in fs:
                if not f.endswith('.txt'):
                    continue
                lines = open(os.path.join(root, f)).read().splitlines()
                if not lines or ' combined' not in lines[0]:
                    continue
                kic = int(f[:-4]); q = bl = None
                for l in lines:
                    m = re.match(r'data quarters (\d+) baseline_d ([0-9.]+)', l)
                    if m:
                        q, bl = int(m.group(1)), float(m.group(2))
                g = logg.get(kic)
                gs = int(g is not None and g < 3.5 and ((bl is not None and bl < 186) or (q is not None and q < 2)))
                for l in lines:
                    t = l.split()
                    if t[:1] != ['flag']:
                        continue
                    kv = dict(zip(t[2::2], t[3::2]))
                    c12 = int(kv['carried12'])
                    w.writerow([kic, t[1], kv['pass'], kv['dur'], kv['period'], kv['mes'], kv['events'], kv['f1'], c12,
                                g, q, bl, gs, int(c12 or gs)])


if __name__ == '__main__':
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2:])
