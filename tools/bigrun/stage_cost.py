#!/usr/bin/env python3
"""Cost of one big-run stage from the machines' own records (docs/bigrun_plan.md).
Usage: stage_cost.py res/results/STAGE [--ledger res/ledger.csv]
Per machine dir (<label>-<iid>/): instance.json (written just before the destroy: rate, bid, start_date, billed
traffic), destroy.log (destroy time), live/stars (sources), PREEMPTED marker. GPU+storage = hourly rate x (destroy -
start); downloads = inet_down_billed (Vast reports KB: b02s1 had 7,245,660 for 667 sources = 7.2 GB) / 1e6 GB x inet_down_cost, else ~7 MB per source x inet_down_cost (estimate, flagged).
The authoritative number is Vast's invoice / the credit change; this is the per-stage estimate used for projections."""
import argparse, csv, glob, json, os, sys
from datetime import datetime, timezone

a = argparse.ArgumentParser(); a.add_argument('stage_dir'); a.add_argument('--ledger', default=None)
a = a.parse_args()
led = {}
lp = a.ledger or os.path.join(os.path.dirname(os.path.dirname(a.stage_dir.rstrip('/'))), 'ledger.csv')
if os.path.exists(lp):
    for r in csv.DictReader(open(lp)):
        led[str(r.get('id'))] = r
tot = dict(machines=0, preempted=0, hours=0.0, gpu=0.0, dl=0.0, sources=0, searched=0)
est_dl = False
print(f"{'machine':40s} {'rate':>6s} {'hours':>6s} {'gpu$':>7s} {'dl$':>6s} {'srcs':>6s} preempted")
for d in sorted(glob.glob(os.path.join(a.stage_dir, '*/'))):
    name = os.path.basename(d.rstrip('/')); iid = name.rsplit('-', 1)[-1]
    try: j = json.load(open(os.path.join(d, 'instance.json')))
    except Exception: j = {}
    rate = j.get('bid_price') if j.get('is_bid') and j.get('bid_price') else None
    if rate is None and iid in led:
        try: rate = float(led[iid]['rate'])
        except ValueError: rate = None
    if rate is None: rate = j.get('dph_total') or 0.0
    start = j.get('start_date'); end = None
    dl_log = os.path.join(d, 'destroy.log')
    if os.path.exists(dl_log): end = os.path.getmtime(dl_log)
    if start is None and iid in led:
        try: start = datetime.fromisoformat(led[iid]['utc'].replace('Z', '+00:00')).timestamp()
        except Exception: start = None
    hours = max(0.0, (end - start) / 3600) if (start and end) else 0.0
    srcs = len(glob.glob(os.path.join(d, 'live', 'stars', '*.txt')))
    searched = 0
    for f in glob.glob(os.path.join(d, 'live', 'stars', '*.txt')):
        with open(f) as fh:
            if ' ok' in fh.readline(): searched += 1
    billed = j.get('inet_down_billed')
    cost_gb = j.get('inet_down_cost') or 0.0
    if billed is not None: dl = float(billed) / 1e6 * cost_gb   # KB -> GB
    else: dl = srcs * 0.007 * cost_gb; est_dl = True
    pre = os.path.exists(os.path.join(d, 'PREEMPTED'))
    gpu = rate * hours
    print(f'{name:40s} {rate:6.3f} {hours:6.2f} {gpu:7.3f} {dl:6.3f} {srcs:6d} {"yes" if pre else ""}')
    tot['machines'] += 1; tot['preempted'] += pre; tot['hours'] += hours; tot['gpu'] += gpu; tot['dl'] += dl
    tot['sources'] += srcs; tot['searched'] += searched
t = tot['gpu'] + tot['dl']
print(f"total: {tot['machines']} machines ({tot['preempted']} preempted), {tot['hours']:.2f} machine-hours, GPU+storage ${tot['gpu']:.3f}, "
      f"downloads ${tot['dl']:.3f}{' (estimated)' if est_dl else ''}, all ${t:.3f}; {tot['sources']} sources with a result "
      f"({tot['searched']} searched ok) -> ${1000 * t / max(tot['sources'], 1):.3f} per 1,000 sources with a result")
