"""Verification sample for a stage: N random stars of the frozen list plus N stars that host DR25 TCEs,
drawn with a fixed seed, to be rerun with NASA's own Octave code up to the fold inputs (pipeline v1,
gap filling in check mode: pilot_verify.conf) and compared star by star (pilot_report.py --compare).
Usage: sample_list.py LIST dr25_tce.csv N SEED > sample.txt"""
import csv, random, sys
lst = [int(l) for l in open(sys.argv[1]) if l.strip().isdigit()]
hosts = {int(r['kepid']) for r in csv.DictReader(open(sys.argv[2]))}
n, rng = int(sys.argv[3]), random.Random(int(sys.argv[4]))
a = rng.sample(lst, n); rest = sorted(set(k for k in lst if k in hosts) - set(a))
b = rng.sample(rest, min(n, len(rest)))
print('\n'.join(str(k) for k in sorted(set(a + b))))
