#!/usr/bin/env python3
"""Second-pass vetting of K2 detections: bad-time veto from the whole population, plus shape cuts.

K2 systematics (thruster firings, momentum dumps, safe-mode recoveries, pointing jumps) hit every star of a
campaign at the same times, so their false events pile up at those times across thousands of stars. This
script reads detection tables from k2_summarize.py, puts every predicted event (t0 + k P, k < n) of every
detection into 0.25 d bins of absolute time, counts distinct stars per bin, and marks a bin bad when its
count is more than --bad-sigma robust standard deviations above the median of the bins within +-10 d. A detection is
vetoed (bad_times) when half or more of its events fall in bad bins, or fewer than 3 events are left
outside them. The population for the bad bins is the --pop table(s) (the normal run); the same bins are
used for every table scored, so an inverted-flux table is judged against the normal population's bad times.

Then shape cuts on what is left: n >= --min-n events, MES without the strongest event >= --min-wo x MES,
MES >= --min-mes, cdpp <= --max-cdpp, ncommon < --common.
Writes <table>.vet2.tsv (input columns + nbad, vet2) for each scored table and prints the counts.
Usage: k2_vet2.py --pop normal.tsv [--pop more.tsv] [--known-col] normal.tsv inv.tsv
"""
import argparse
import csv
import math
from collections import defaultdict

BIN = 0.25


def load(p):
    with open(p) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def events(r):
    P, t0, n = float(r["P"]), float(r["t0"]), int(r["n"])
    return [t0 + k * P for k in range(max(n, 0))]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pop", action="append", required=True)
    ap.add_argument("--bad-sigma", type=float, default=5.0)
    ap.add_argument("--min-n", type=int, default=3)
    ap.add_argument("--min-wo", type=float, default=0.6)
    ap.add_argument("--min-wo-abs", type=float, default=5.0)   # as k2_summarize.py: MES without the largest event < 5
    ap.add_argument("--min-mes", type=float, default=7.1)
    ap.add_argument("--max-cdpp", type=float, default=2000.0)
    ap.add_argument("--common", type=int, default=4)
    ap.add_argument("tables", nargs="+")
    a = ap.parse_args()

    # distinct stars per 0.25 d bin of absolute time over the population (campaigns don't overlap in time,
    # so no campaign label is needed); a bin is bad when its count is more than --bad-sigma robust standard
    # deviations above the median of the non-empty bins within +-10 d
    stars_in = defaultdict(set)
    for p in a.pop:
        for r in load(p):
            for t in events(r):
                stars_in[int(math.floor(t / BIN))].add(r["epic"])
    cnt = {b: len(s) for b, s in stars_in.items()}
    bad = set()
    W = int(10 / BIN)
    for b, c in cnt.items():
        v = sorted(cnt[x] for x in range(b - W, b + W + 1) if x in cnt)
        med = v[len(v) // 2]
        mad = sorted(abs(x - med) for x in v)[len(v) // 2] or 1
        if len(v) >= 20 and c > med + a.bad_sigma * 1.4826 * mad:
            bad.add(b)
    print(f"{len(cnt)} non-empty bins, {len(bad)} bad")

    for p in a.tables:
        rows = load(p)
        out = p.rsplit(".", 1)[0] + ".vet2.tsv"
        keep = 0
        for r in rows:
            ev = events(r)
            nbad = sum(int(math.floor(t / BIN)) in bad for t in ev)
            fails = []
            if ev and (nbad >= 0.5 * len(ev) or len(ev) - nbad < 3):
                fails.append("bad_times")
            mes, n = float(r["mes"]), int(r["n"])
            if n < a.min_n:
                fails.append("few_transits")
            # same rule as the first pass, k2_summarize.py (DeepSeek audit 2026-12-17: the absolute floor was missing)
            if float(r["mes_wo"]) < a.min_wo * mes or float(r["mes_wo"]) < a.min_wo_abs:
                fails.append("single_event")
            if mes < a.min_mes:
                fails.append("low_mes")
            cd = float(r["cdpp"]) if r["cdpp"] not in ("", "nan") else float("nan")
            if not (cd <= a.max_cdpp):
                fails.append("noisy")
            if int(r["ncommon"]) >= a.common:
                fails.append("common_mode")
            if int(r["good"]) < 1000:
                fails.append("short_span")
            r["nbad"] = nbad
            r["vet2"] = ",".join(fails) or "-"
            keep += r["vet2"] == "-"
        cols = list(rows[0].keys()) if rows else []
        with open(out, "w") as fh:
            fh.write("\t".join(cols) + "\n")
            for r in rows:
                fh.write("\t".join(str(r[c]) for c in cols) + "\n")
        nst = len({(r["epic"], r["camp"]) for r in rows if r["vet2"] == "-"})
        print(f"{p}: {len(rows)} detections, {keep} pass ({nst} star-campaigns) -> {out}")


if __name__ == "__main__":
    main()
