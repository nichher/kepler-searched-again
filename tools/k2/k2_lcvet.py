#!/usr/bin/env python3
"""Light-curve vetting of K2 detections (third pass, a few hundred to a few thousand signals).

For each detection (epic, campaign, P, t0, duration) the light curve is prepared exactly as for the search
(k2_dump.prepare: quality cuts, pointing decorrelation, slow-trend removal) and these are measured on the
phase-folded flux, using only cadences within the box of the transit (+-dur/2) and a local
out-of-transit ring (dur/2 .. 2 dur on each side):
  depth, snr        box depth (ppm) and depth / its white-noise error
  emp_z             depth against the same box placed at 300 random epochs at the same period:
                    (depth - median) / (1.4826 MAD) -- an empirical, red-noise-aware significance
  emp_rank          fraction of random epochs with a depth >= the signal's (0 = none)
  oe_sig            |odd - even depth| / error (eclipsing binary at twice the period)
  sec_snr           depth at phase 0.5 / its error (secondary eclipse: eclipsing binary)
  ev_chi2, ev_max   per-event depth chi2 per degree of freedom about the mean depth, and the share of the
                    summed event depth carried by the strongest event (one-event "transits")
  nev               events with at least 3 in-transit cadences
  dur_ratio         duration / the longest central-transit duration of a Sun-density star at that period
Flags (all listed): low_emp (emp_z < --min-emp), few_events (nev < 3), one_event (ev_max > 0.6),
odd_even (oe_sig > 3 and odd/even depths differ by > 25% of the depth), secondary (sec_snr > 3 and > 10% of
the depth: possible EB), long_dur (dur_ratio > 3), inconsistent (ev_chi2 > 4 and event depths scatter by
> 50% of the depth).
Input: a TSV with columns epic, camp, P, t0, dur (hours) [, any others, copied]; the light-curve files come
from MAST's public S3 bucket (cached in --cache). Output: TSV with the input columns plus the metrics.
Usage: k2_lcvet.py --jobs tools/k2/k2_jobs.txt.gz --cache DIR [--invert] --out out.tsv in.tsv
"""
import argparse
import csv
import gzip
import math
import os
import sys
import urllib.request
from concurrent.futures import ThreadPoolExecutor

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import k2_dump as kd  # noqa: E402

S3 = "https://stpubdata.s3.amazonaws.com/k2/public/lightcurves/"


def camp_job(c):
    """campaign as in the jobs file: the FITS header (and so the search output) says 101/102 and 111/112
    for the two halves of campaigns 10 and 11"""
    c = int(c)
    return str(c // 10) if c >= 100 else str(c)


def fetch(key, cache):
    dst = os.path.join(cache, key.replace("/", "_"))
    if not os.path.exists(dst) or os.path.getsize(dst) == 0:
        tmp = dst + ".part"
        for _ in range(3):
            try:
                urllib.request.urlretrieve(S3 + key, tmp)
                os.replace(tmp, dst)
                break
            except Exception:
                pass
    return dst if os.path.exists(dst) else None


def light_curve(files, invert):
    trim_d = float(os.environ.get("K2_TRIM_START_D", "0.5"))
    knot_d = float(os.environ.get("K2_KNOT_D", "1.5"))
    decor_w = float(os.environ.get("K2_DECOR_D", "3"))
    ts, fs = [], []
    for f in files:
        p = kd.read_file(f, trim_d)
        if p is None:
            continue
        prep = kd.prepare(p, trim_d, decor_w, knot_d, "auto")
        if prep is None:
            continue
        col, g, fg, n6 = prep
        ts.append(p["t"][g] + kd.BJD_TO_MJD)
        fs.append(-fg if invert else fg)
    if not ts:
        return None, None
    t = np.concatenate(ts); f = np.concatenate(fs)
    o = np.argsort(t)
    return t[o], f[o]


def box_depth(t, f, P, t0, dur_d):
    """depth = local out-of-transit mean - in-transit mean (positive for a dip), with per-event depths."""
    ph = ((t - t0) / P + 0.5) % 1.0 - 0.5          # phase in [-0.5, 0.5), transit at 0
    dt = ph * P
    inn = np.abs(dt) < dur_d / 2
    ring = (np.abs(dt) >= dur_d / 2) & (np.abs(dt) < 2 * dur_d)
    if inn.sum() < 3 or ring.sum() < 6:
        return None
    d = f[ring].mean() - f[inn].mean()
    ep = np.round((t - t0) / P).astype(int)
    evs = []
    for e in np.unique(ep[inn]):
        mi = inn & (ep == e); mr = ring & (ep == e)
        if mi.sum() >= 3 and mr.sum() >= 3:
            evs.append((e, f[mr].mean() - f[mi].mean(), mi.sum()))
    return d, inn.sum(), evs


def vet(row, t, f, rng, min_emp):
    P, t0, dur_d = float(row["P"]), float(row["t0"]), float(row["dur"]) / 24.0
    out = dict(depth="nan", snr="nan", emp_z="nan", emp_rank="nan", oe_sig="nan", oe_frac="nan", sec_snr="nan",
               sec_frac="nan", ev_chi2="nan", ev_rms="nan", ev_max="nan", nev=0, dur_ratio="nan", lcvet="no_data")
    if t is None:
        return out
    sig = kd.robust_sigma(f)
    r = box_depth(t, f, P, t0, dur_d)
    if r is None or not np.isfinite(sig):
        out["lcvet"] = "no_in_transit_data"
        return out
    d, nin, evs = r
    err = sig / math.sqrt(nin)
    trials = []
    for s in rng.uniform(0.1, 0.9, 300):            # random epochs, away from the signal itself
        rr = box_depth(t, f, P, t0 + s * P, dur_d)
        if rr is not None:
            trials.append(rr[0])
    trials = np.array(trials)
    med = np.median(trials) if len(trials) else 0.0
    mad = 1.4826 * np.median(np.abs(trials - med)) if len(trials) else np.nan
    emp_z = (d - med) / mad if mad and np.isfinite(mad) else np.nan
    emp_rank = float((trials >= d).mean()) if len(trials) else np.nan
    # odd / even
    odd = [x for x in evs if x[0] % 2]; even = [x for x in evs if not x[0] % 2]
    oe = oef = np.nan
    if odd and even:
        do = np.average([x[1] for x in odd], weights=[x[2] for x in odd])
        de = np.average([x[1] for x in even], weights=[x[2] for x in even])
        no = sum(x[2] for x in odd); ne = sum(x[2] for x in even)
        oe = abs(do - de) / (sig * math.sqrt(1 / no + 1 / ne))
        oef = abs(do - de) / d if d > 0 else np.nan
    # secondary at phase 0.5
    rs = box_depth(t, f, P, t0 + P / 2, dur_d)
    sec = rs[0] / (sig / math.sqrt(rs[1])) if rs is not None else np.nan
    secf = rs[0] / d if rs is not None and d > 0 else np.nan
    # per-event consistency
    chi2 = evmax = evrms = np.nan
    if len(evs) >= 2:
        de = np.array([x[1] for x in evs]); ne = np.array([x[2] for x in evs])
        ee = sig / np.sqrt(ne)
        chi2 = float(np.sum(((de - d) / ee) ** 2) / (len(evs) - 1))
        pos = np.clip(de, 0, None)
        evmax = float(pos.max() / pos.sum()) if pos.sum() > 0 else 1.0
        evrms = float(np.std(de) / d) if d > 0 else np.nan
    # longest central duration for a Sun-density star: 13 h (P / 365 d)^(1/3)
    dmax = 13.0 * (P / 365.25) ** (1 / 3)
    flags = []
    if not (emp_z >= min_emp):
        flags.append("low_emp")
    if len(evs) < 3:
        flags.append("few_events")
    if evmax > 0.6:
        flags.append("one_event")
    if oe > 3 and oef > 0.25:
        flags.append("odd_even")
    if sec > 3 and secf > 0.1:
        flags.append("secondary")
    if float(row["dur"]) / dmax > 3:
        flags.append("long_dur")
    if chi2 > 4 and evrms > 0.5:
        flags.append("inconsistent")
    out.update(depth=f"{d * 1e6:.1f}", snr=f"{d / err:.2f}", emp_z=f"{emp_z:.2f}", emp_rank=f"{emp_rank:.3f}",
               oe_sig=f"{oe:.2f}", oe_frac=f"{oef:.2f}", sec_snr=f"{sec:.2f}", sec_frac=f"{secf:.2f}",
               ev_chi2=f"{chi2:.2f}", ev_rms=f"{evrms:.2f}", ev_max=f"{evmax:.2f}",
               nev=len(evs), dur_ratio=f"{float(row['dur']) / dmax:.2f}", lcvet=",".join(flags) or "pass")
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", required=True)
    ap.add_argument("--cache", required=True)
    ap.add_argument("--invert", action="store_true")
    ap.add_argument("--min-emp", type=float, default=7.0)
    ap.add_argument("--threads", type=int, default=32)
    ap.add_argument("--out", required=True)
    ap.add_argument("table")
    a = ap.parse_args()
    os.makedirs(a.cache, exist_ok=True)
    with open(a.table) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    want = {(r["epic"], camp_job(r["camp"])) for r in rows}
    keys = {}
    with gzip.open(a.jobs, "rt") as fh:
        for line in fh:
            w = line.split()
            if (w[0], w[1]) in want:
                keys[(w[0], w[1])] = w[2:]
    allkeys = sorted({k for v in keys.values() for k in v})
    with ThreadPoolExecutor(a.threads) as ex:
        paths = dict(zip(allkeys, ex.map(lambda k: fetch(k, a.cache), allkeys)))
    lc = {}
    rng = np.random.default_rng(12345)
    cols = list(rows[0].keys()) + ["depth", "snr", "emp_z", "emp_rank", "oe_sig", "oe_frac", "sec_snr", "sec_frac", "ev_chi2", "ev_rms",
                                   "ev_max", "nev", "dur_ratio", "lcvet"]
    with open(a.out, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            sc = (r["epic"], camp_job(r["camp"]))
            if sc not in lc:
                files = [paths.get(k) for k in keys.get(sc, [])]
                files = [p for p in files if p]
                try:
                    lc = {sc: light_curve(files, a.invert) if files else (None, None)}
                except Exception as e:  # a broken file: no data for this star
                    print(f"{sc}: {e}", file=sys.stderr)
                    lc = {sc: (None, None)}
            t, f = lc[sc]
            r.update(vet(r, t, f, rng, a.min_emp))
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")
            fh.flush()


if __name__ == "__main__":
    main()
