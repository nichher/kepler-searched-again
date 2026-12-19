#!/usr/bin/env python3
"""Throughput of one Vultr combined-pass bench machine (scripts/vultr_cmb.sh fetch).
Usage: vultr_cmb_rate.py RESULT_DIR PRICE_PER_H VM_START_EPOCH
RESULT_DIR/timeline.txt lines: "epoch n_results searching_epoch phase..." (one per minute, from the poll);
RESULT_DIR/live/stars/*.txt: first line "status KIC ok|fail|...". Prints stars/hour and $ per 1,000 stars."""
import os, sys, glob

d, price, t0 = sys.argv[1], float(sys.argv[2]), int(sys.argv[3])
tl = []
for line in open(os.path.join(d, "timeline.txt")) if os.path.exists(os.path.join(d, "timeline.txt")) else []:
    p = line.split()
    if len(p) >= 3 and p[0].isdigit() and p[1].isdigit() and p[2].isdigit():
        tl.append((int(p[0]), int(p[1]), int(p[2])))
st = {}
for f in glob.glob(os.path.join(d, "live", "stars", "*.txt")):
    with open(f) as fh:
        w = fh.readline().split()
    st[w[2] if len(w) > 2 else "?"] = st.get(w[2] if len(w) > 2 else "?", 0) + 1
n = sum(st.values())
print(f"results: {n} ({', '.join(f'{k} {v}' for k, v in sorted(st.items()))})")
if not tl:
    print("no timeline"); sys.exit(0)
s = max(x[2] for x in tl)
end = tl[-1][0]
print(f"VM start -> searching (setup incl. boot): {(s - t0) / 60:.1f} min" if s else "search never started")
if s and n:
    nfin = tl[-1][1]
    tfin = next(t for t, k, _ in tl if k == nfin)          # first poll that saw the final count
    hrs = (tfin - s) / 3600
    if hrs > 0:
        r = nfin / hrs
        print(f"whole search window: {nfin} results in {hrs * 60:.1f} min = {r:.0f} stars/h")
    # steady state: the last 30 min of polls before the count stopped growing, skipping the first 10 min (queue fill)
    pts = [(t, k) for t, k, _ in tl if s + 600 <= t <= tfin]
    if len(pts) >= 2 and pts[-1][0] > pts[0][0]:
        a = [p for p in pts if p[0] >= pts[-1][0] - 1800][0]
        b = pts[-1]
        if b[0] > a[0]:
            rs = (b[1] - a[1]) / ((b[0] - a[0]) / 3600)
            print(f"steady state ({(b[0] - a[0]) / 60:.0f} min window): {rs:.0f} stars/h -> ${price / rs * 1000:.2f} per 1,000 stars at ${price:.3f}/h" if rs > 0 else "steady state: no growth")
    allin = (end - t0) / 3600 * price
    print(f"all-in this bench (VM start to last poll, {(end - t0) / 60:.0f} min): ${allin:.2f} for {n} stars = ${allin / n * 1000:.2f} per 1,000")
