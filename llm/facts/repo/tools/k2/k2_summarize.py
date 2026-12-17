#!/usr/bin/env python3
"""First-pass vetting of K2 search results (chunk files from scripts/k2/k2_machine.sh).

Reads chunk .txt.gz files (k2dump, tce, best, star, fold lines), keeps every search-pass detection
(tce line, MES >= 7.1) and labels it:
  * known      : same EPIC as a known K2 planet or candidate (NASA Exoplanet Archive k2pandc table,
                 --known CSV) whose period matches within 1% (or at 1/2, 2, 1/3, 3 x)
  * known_star : same EPIC as a known one, other period (a possible extra signal in a known system)
  * fails      : reasons the signal looks like noise or systematics, comma-separated:
      few_transits (< 3 events), single_event (MES without the largest event < 0.6 x MES or < 5),
      common_mode (period and epoch shared by >= --common stars of the campaign: spacecraft systematics),
      noisy (6.5 h robust noise > --max-cdpp ppm), short_span (fewer than 1000 good cadences)
Writes a TSV of all detections and prints a summary. Signals of interest = detections with no fails
and not known; they still need a closer look (light-curve plots, centroids, odd/even), they are not planets.
Usage: k2_summarize.py --known k2pandc.csv[.gz] --out detections.tsv chunk*.txt.gz
"""
import argparse
import csv
import gzip
import io
import math
from collections import Counter, defaultdict


def opener(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


def load_known(path):
    known = defaultdict(list)
    if not path:
        return known
    with opener(path) as fh:
        rows = csv.DictReader(line for line in fh if not line.startswith("#"))
        for r in rows:
            name = r.get("epic_hostname") or r.get("hostname") or ""
            epic = None
            for tok in (name, r.get("epic_candname", ""), r.get("hd_name", "")):
                if tok and "EPIC" in tok:
                    digits = "".join(ch for ch in tok.split("EPIC")[1] if ch.isdigit())[:9]
                    if len(digits) == 9:
                        epic = int(digits)
                        break
            if epic is None:
                continue
            try:
                p = float(r.get("pl_orbper") or "nan")
            except ValueError:
                p = float("nan")
            known[epic].append((p, r.get("pl_name") or r.get("epic_candname") or "?", r.get("disposition") or "?"))
    return known


def period_match(p, q, tol=0.01):
    if not (p > 0 and q > 0):
        return False
    for f in (1, 0.5, 2, 1 / 3, 3):
        if abs(p / (q * f) - 1) < tol:
            return True
    return False


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--known")
    ap.add_argument("--out", default="k2_detections.tsv")
    ap.add_argument("--common", type=int, default=4)
    ap.add_argument("--max-cdpp", type=float, default=2000.0)
    ap.add_argument("files", nargs="+")
    a = ap.parse_args()
    known = load_known(a.known)
    meta = {}
    dets = []
    nstar = Counter()
    for f in a.files:
        with opener(f) as fh:
            camp_of = {}
            for line in fh:
                w = line.split()
                if not w:
                    continue
                if w[0] == "k2dump" and len(w) > 2 and w[2] != "-":
                    epic, camp = int(w[1]), int(w[2])
                    cd = float(w[w.index("cdpp_ppm") + 1]) if "cdpp_ppm" in w else float("nan")
                    good = int(w[w.index("good") + 1]) if "good" in w else 0
                    meta[(epic, camp)] = (cd, good)
                    camp_of[epic] = camp
                elif w[0] == "star":
                    nstar["ok" if w[2] == "ok" else "fail"] += 1
                elif w[0] == "tce" and len(w) >= 11:
                    if "det" in w and w[w.index("det") + 1] == "0":
                        continue
                    epic = int(w[1])
                    dets.append(dict(epic=epic, camp=camp_of.get(epic, -1), pas=int(w[2]), dur=float(w[3]),
                                     mes=float(w[4]), P=float(w[5]), t0=float(w[6]), n=int(w[7]),
                                     maxses=float(w[8]), mes_wo=float(w[9])))
    # common mode: same campaign, period within 0.2% and epoch (mod P) within 0.1 d
    by_camp = defaultdict(list)
    for d in dets:
        by_camp[d["camp"]].append(d)
    for camp, ds in by_camp.items():
        ds.sort(key=lambda d: d["P"])
        for i, d in enumerate(ds):
            stars = {d["epic"]}
            j = i - 1
            while j >= 0 and d["P"] - ds[j]["P"] < 0.002 * d["P"]:
                j -= 1
            for e in ds[j + 1:]:
                if e["P"] - d["P"] > 0.002 * d["P"]:
                    break
                dt = (e["t0"] - d["t0"]) % d["P"]
                if min(dt, d["P"] - dt) < 0.1:
                    stars.add(e["epic"])
            d["ncommon"] = len(stars)
    out = []
    for d in dets:
        cd, good = meta.get((d["epic"], d["camp"]), (float("nan"), 0))
        fails = []
        if d["n"] < 3:
            fails.append("few_transits")
        if d["mes_wo"] < 0.6 * d["mes"] or d["mes_wo"] < 5:
            fails.append("single_event")
        if d.get("ncommon", 1) >= a.common:
            fails.append("common_mode")
        if not (cd <= a.max_cdpp):
            fails.append("noisy")
        if good < 1000:
            fails.append("short_span")
        k = known.get(d["epic"], [])
        match = [x for x in k if period_match(d["P"], x[0])]
        d.update(cdpp=cd, good=good, fails=",".join(fails) or "-",
                 known=(match[0][1] + ":" + match[0][2]) if match else ("star:" + k[0][1]) if k else "-")
        out.append(d)
    cols = ["epic", "camp", "pas", "dur", "mes", "P", "t0", "n", "maxses", "mes_wo", "ncommon", "cdpp", "good", "fails", "known"]
    with open(a.out, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for d in sorted(out, key=lambda d: (-d["mes"])):
            fh.write("\t".join(str(d.get(c, "")) for c in cols) + "\n")
    clean = [d for d in out if d["fails"] == "-"]
    print(f"stars searched ok {nstar['ok']}, failed {nstar['fail']}; detections {len(out)}; "
          f"passing first-pass vetting {len(clean)}")
    print(f"  of those matching a known K2 planet or candidate: {sum(d['known'] != '-' and not d['known'].startswith('star:') for d in clean)}")
    print(f"  in a known system at another period: {sum(d['known'].startswith('star:') for d in clean)}")
    print(f"  new signals of interest: {sum(d['known'] == '-' for d in clean)}")
    print("  fail reasons:", dict(Counter(r for d in out for r in d["fails"].split(",") if r != "-")))
    kn_all = sum(len(v) for v in known.values())
    if kn_all:
        rec = {e for e, v in known.items() if any(period_match(d["P"], x[0]) for d in out if d["epic"] == e for x in v)}
        print(f"  known K2 systems with a period match among all detections: {len(rec)} of {len(known)}")


if __name__ == "__main__":
    main()
