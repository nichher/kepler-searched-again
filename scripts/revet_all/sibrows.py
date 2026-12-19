"""Every search detection (det) of each ok star of an unpacked batch, as --siblings rows: sibrows.py UNPACKED OUT.csv.
Unlike batch_candidates.py, known (TCE/KOI-matched) detections are kept: the search masked them all."""
import csv, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools', 'analysis'))
import kr_common as kc
status, lines = kc.read_results([sys.argv[1]])
with open(sys.argv[2], 'w', newline='') as fh:
    w = csv.writer(fh); w.writerow(['kic', 'pass', 'period_d', 'epoch_mjd', 'duration_h'])
    for k in status:
        if status[k][0] != 'ok': continue
        for d in kc.passes(lines.get(k, []), 6):
            if d['det']: w.writerow([k, d['ps'], d['P'], d['E'], d['dur']])
