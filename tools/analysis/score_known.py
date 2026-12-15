#!/usr/bin/env python3
"""Score search output against data/usp_known.csv (Task 16).

Usage:
    python3 tools/analysis/score_known.py STARDIR [STARDIR ...]
        [--known PATH] [--out PREFIX] [--ptol FRAC]

Under each STARDIR, star files match **/stars/*.txt. A star file is
usable only if its first line contains ' ok '. Detections are lines
starting 'tce ' with whitespace fields:

    tce kic pass dur_h mes P_days epoch_mjd nev sesmax mes_wo X det ...

Field index 11 (zero-based) is the det flag, per the task spec; only
det == 1 lines are kept. (The named fields alone would put det at
index 10, so there is one further field, shown as X above, before det.
Change DET_INDEX below if that assumption is wrong.)

Epochs in star files are MJD. Epochs in usp_known.csv are BKJD, so
MJD = BKJD + 54832.5.

A known row on a searched KIC is recovered when any det == 1 TCE on
that KIC has period within --ptol (fractional, default 0.001) of
m * P for m in {1, 1/2, 2, 1/3, 3} and an epoch within
max(duration_h / 48, 0.1 d) of a known transit time, folding the
epoch difference by the known period. Here duration_h is the known
row's duration_h column (half a duration, in days); if it is missing,
the 0.1 d floor applies. If several TCEs match one known row, the
highest-MES one is recorded.

A KIC counts as searched if it has a usable star file. The KIC is
taken from, in order: a purely numeric file name stem, any integer
token in the first line, or the kic field of a tce line in the file.
Known rows on KICs with no usable star file are counted as not
searched, not missed.

Outputs:
    stdout summary: searched / recovered / missed, split by
        disposition and by period bins 0.17-0.3, 0.3-0.5, 0.5-0.75,
        0.75-1.0 d (bins are [lo, hi), last bin includes 1.0).
    PREFIX_rows.csv: one row per known row on a searched KIC, in
        usp_known.csv order. recovered is 1 or 0; det_P, det_mes,
        alias_m and det_pass describe the recorded match and are
        empty when missed. alias_m is m as a number (1, 0.5, 2,
        0.333333, 3).
    PREFIX_new.csv: det == 1 TCEs with P < 1 d that match no known
        row on that KIC (same matching rules), sorted by kic, P.

--out PREFIX defaults to 'uspscore'. --known defaults to
data/usp_known.csv relative to the current directory if that exists,
else relative to the repository root (two levels above this file).

Python 3 standard library only, no network.
"""

import argparse
import csv
import glob
import os
import sys
from collections import defaultdict

DET_INDEX = 11
BKJD_TO_MJD = 54832.5
ALIASES = (1.0, 0.5, 2.0, 1.0 / 3.0, 3.0)
DISPOSITIONS = ("confirmed", "candidate", "false positive")
PERIOD_BINS = ((0.17, 0.3), (0.3, 0.5), (0.5, 0.75), (0.75, 1.0))


def parse_float(text):
    """Return float(text), or None if blank/unparseable."""
    try:
        return float(text)
    except (TypeError, ValueError):
        return None


def read_known(path):
    """Read usp_known.csv into a list of dicts, preserving order."""
    rows = []
    with open(path, newline="") as handle:
        for raw in csv.DictReader(handle):
            kic = parse_float(raw.get("kic"))
            period = parse_float(raw.get("period_d"))
            if kic is None or period is None or period <= 0:
                continue
            epoch_bkjd = parse_float(raw.get("epoch_bkjd"))
            rows.append({
                "kic": int(kic),
                "koi": (raw.get("koi") or "").strip(),
                "period_d": period,
                "epoch_mjd": (None if epoch_bkjd is None
                              else epoch_bkjd + BKJD_TO_MJD),
                "depth_ppm": (raw.get("depth_ppm") or "").strip(),
                "duration_h": parse_float(raw.get("duration_h")),
                "disposition": (raw.get("disposition") or "").strip(),
            })
    return rows


def read_star_files(stardirs):
    """Return (searched_kics, tces_by_kic) from usable star files.

    tces_by_kic maps kic -> list of det == 1 TCE dicts. Identical
    TCE lines seen via overlapping STARDIRs are de-duplicated.
    """
    searched = set()
    tces_by_kic = defaultdict(list)
    seen_files = set()
    seen_tces = set()
    for stardir in stardirs:
        pattern = os.path.join(stardir, "**", "stars", "*.txt")
        for path in sorted(glob.glob(pattern, recursive=True)):
            real = os.path.realpath(path)
            if real in seen_files:
                continue
            seen_files.add(real)
            with open(path, errors="replace") as handle:
                lines = handle.readlines()
            if not lines or " ok " not in lines[0]:
                continue
            file_kics = set()
            stem = os.path.splitext(os.path.basename(path))[0]
            if stem.isdigit():
                file_kics.add(int(stem))
            head = lines[0].split()   # "status KIC ok ...": only the KIC field, not timing numbers
            if len(head) > 1 and head[0] == "status" and head[1].isdigit():
                file_kics.add(int(head[1]))
            for line in lines:
                if not line.startswith("tce "):
                    continue
                fields = line.split()
                if len(fields) <= DET_INDEX:
                    continue
                kic = parse_float(fields[1])
                if kic is None:
                    continue
                kic = int(kic)
                file_kics.add(kic)
                det = parse_float(fields[DET_INDEX])
                if det != 1:
                    continue
                dur_h = parse_float(fields[3])
                mes = parse_float(fields[4])
                period = parse_float(fields[5])
                epoch = parse_float(fields[6])
                if period is None or period <= 0 or epoch is None:
                    continue
                tce = {
                    "kic": kic,
                    "pass": fields[2],
                    "dur_h": dur_h,
                    "mes": mes,
                    "period": period,
                    "epoch": epoch,
                }
                key = (kic, tce["pass"], dur_h, mes, period, epoch)
                if key in seen_tces:
                    continue
                seen_tces.add(key)
                tces_by_kic[kic].append(tce)
            searched.update(file_kics)
    return searched, tces_by_kic


def match_alias(known, tce, ptol):
    """Return alias m if tce matches known row, else None."""
    period = known["period_d"]
    for m in ALIASES:
        target = m * period
        if abs(tce["period"] - target) > ptol * target:
            continue
        if known["epoch_mjd"] is not None:
            tol = 0.1
            if known["duration_h"] is not None:
                tol = max(known["duration_h"] / 48.0, 0.1)
            diff = (tce["epoch"] - known["epoch_mjd"]) % period
            if diff > period / 2.0:
                diff -= period
            if abs(diff) > tol:
                continue
        return m
    return None


def best_match(known, tces, ptol):
    """Return (tce, m) for the highest-MES matching TCE, or None."""
    best = None
    for tce in tces:
        m = match_alias(known, tce, ptol)
        if m is None:
            continue
        mes = tce["mes"] if tce["mes"] is not None else float("-inf")
        if best is None or mes > best[0]:
            best = (mes, tce, m)
    if best is None:
        return None
    return best[1], best[2]


def period_bin(period):
    """Return the PERIOD_BINS index for period, or None."""
    for index, (lo, hi) in enumerate(PERIOD_BINS):
        if lo <= period < hi:
            return index
    if period == PERIOD_BINS[-1][1]:
        return len(PERIOD_BINS) - 1
    return None


def fmt(value):
    """Format a float compactly for CSV output; '' for None."""
    if value is None:
        return ""
    return "%g" % value


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Score search output against usp_known.csv.")
    parser.add_argument("stardirs", nargs="+", metavar="STARDIR",
                        help="directory tree(s) holding stars/*.txt")
    parser.add_argument("--known", default=None,
                        help="path to usp_known.csv "
                             "(default: data/usp_known.csv)")
    parser.add_argument("--out", default="uspscore", metavar="PREFIX",
                        help="output prefix (default: uspscore)")
    parser.add_argument("--ptol", type=float, default=0.001,
                        help="fractional period tolerance "
                             "(default: 0.001)")
    args = parser.parse_args(argv)

    known_path = args.known
    if known_path is None:
        candidates = [
            os.path.join(os.getcwd(), "data", "usp_known.csv"),
            os.path.join(os.path.dirname(os.path.abspath(__file__)),
                         "..", "..", "data", "usp_known.csv"),
        ]
        known_path = next((c for c in candidates if os.path.exists(c)),
                          candidates[0])

    known_rows = read_known(known_path)
    searched, tces_by_kic = read_star_files(args.stardirs)
    known_by_kic = defaultdict(list)
    for row in known_rows:
        known_by_kic[row["kic"]].append(row)

    results = []  # (known row, match or None), searched rows only
    for row in known_rows:
        if row["kic"] not in searched:
            continue
        match = best_match(row, tces_by_kic.get(row["kic"], []),
                           args.ptol)
        results.append((row, match))
    not_searched = len(known_rows) - len(results)
    recovered = sum(1 for _, match in results if match is not None)

    rows_path = args.out + "_rows.csv"
    with open(rows_path, "w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["kic", "koi", "period_d", "depth_ppm",
                         "disposition", "recovered", "det_P", "det_mes",
                         "alias_m", "det_pass"])
        for row, match in results:
            if match is None:
                writer.writerow([row["kic"], row["koi"],
                                 fmt(row["period_d"]), row["depth_ppm"],
                                 row["disposition"], 0, "", "", "", ""])
            else:
                tce, m = match
                writer.writerow([row["kic"], row["koi"],
                                 fmt(row["period_d"]), row["depth_ppm"],
                                 row["disposition"], 1,
                                 fmt(tce["period"]), fmt(tce["mes"]),
                                 fmt(m), tce["pass"]])

    new_tces = []
    for kic, tces in tces_by_kic.items():
        for tce in tces:
            if tce["period"] >= 1.0:
                continue
            if any(match_alias(row, tce, args.ptol) is not None
                   for row in known_by_kic.get(kic, [])):
                continue
            new_tces.append(tce)
    new_tces.sort(key=lambda t: (t["kic"], t["period"]))

    new_path = args.out + "_new.csv"
    with open(new_path, "w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["kic", "pass", "P", "epoch", "mes", "dur_h"])
        for tce in new_tces:
            writer.writerow([tce["kic"], tce["pass"], fmt(tce["period"]),
                             fmt(tce["epoch"]), fmt(tce["mes"]),
                             fmt(tce["dur_h"])])

    print("known rows: %d (searched %d, not searched %d)"
          % (len(known_rows), len(results), not_searched))
    print("searched known rows: %d" % len(results))
    print("recovered: %d" % recovered)
    print("missed: %d" % (len(results) - recovered))
    print("not searched: %d" % not_searched)
    print("by disposition (searched / recovered / missed):")
    dispositions = list(DISPOSITIONS)
    for row, _ in results:
        if row["disposition"] not in dispositions:
            dispositions.append(row["disposition"])
    for disposition in dispositions:
        subset = [(r, m) for r, m in results
                  if r["disposition"] == disposition]
        rec = sum(1 for _, m in subset if m is not None)
        print("  %s: %d / %d / %d"
              % (disposition, len(subset), rec, len(subset) - rec))
    print("by period bin in days (searched / recovered / missed):")
    for index, (lo, hi) in enumerate(PERIOD_BINS):
        subset = [(r, m) for r, m in results
                  if period_bin(r["period_d"]) == index]
        rec = sum(1 for _, m in subset if m is not None)
        print("  %g-%g: %d / %d / %d"
              % (lo, hi, len(subset), rec, len(subset) - rec))
    print("new USP TCEs (P < 1 d, no known match): %d" % len(new_tces))
    print("wrote %s and %s" % (rows_path, new_path))
    return 0


if __name__ == "__main__":
    sys.exit(main())
