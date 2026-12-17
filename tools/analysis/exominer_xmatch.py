#!/usr/bin/env python3
"""Parse ApJ 926:120 Table 3 MRT (apjac4399t3_mrt.txt) -> scores_dr25.csv, then cross-match.
Usage: python3 -I exominer_xmatch.py MRT_PATH OUT_DIR KOI_FP_CSV TCE_CSV
Byte layout (from the MRT header): 1-9 target_id, 11-12 tce_plnt_num, 14-27 tce_period, 29-38 mes,
40-42 original_label, 44 binary_label, 46-56 astronet, 58-68 exonet, 70-80 exominer, 82-92 exominer_tce."""
import csv, sys, os
mrt, outdir, koi_fp, tce_csv = sys.argv[1:5]
TARGETS = [7287677, 7047824, 5631257, 11259686, 12166755, 10284655]

def fnum(s):
    s = s.strip()
    try: return float(s)
    except ValueError: return None

rows = []
with open(mrt, encoding="ascii", errors="replace") as f:
    lines = f.read().splitlines()
# data start after the last dashed separator line of the header
sep = [i for i, l in enumerate(lines) if l.startswith("-----")]
start = sep[-1] + 1 if sep else 0
for l in lines[start:]:
    if not l.strip(): continue
    l = l.ljust(92)
    try:
        kepid = int(l[0:9]); pn = int(l[10:12])
    except ValueError:
        continue
    rows.append(dict(kepid=kepid, tce_plnt_num=pn, tce_period=fnum(l[13:27]), mes=fnum(l[28:38]),
                     original_label=l[39:42].strip(), binary_label=l[43:44].strip(),
                     astronet=fnum(l[45:56]), exonet=fnum(l[57:68]),
                     exominer_score=fnum(l[69:80]), exominer_tce_score=fnum(l[81:92])))
cols = ["kepid","tce_plnt_num","exominer_score","exominer_tce_score","original_label","binary_label",
        "tce_period","mes","astronet","exonet"]
out = os.path.join(outdir, "scores_dr25.csv")
with open(out, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=cols); w.writeheader(); w.writerows(rows)
print(f"wrote {out}: {len(rows)} rows")
for r in rows[:5]: print({k: r[k] for k in cols})
from collections import Counter
print("labels:", Counter(r["original_label"] for r in rows))
sc = {(r["kepid"], r["tce_plnt_num"]): r for r in rows}
bykep = {}
for r in rows: bykep.setdefault(r["kepid"], []).append(r)

# TCE table for periods (used to match KOI FPs to TCE numbers)
tces = {}
with open(tce_csv) as f:
    for r in csv.DictReader(l for l in f if not l.startswith("#")):
        tces.setdefault(int(r["kepid"]), []).append((int(r["tce_plnt_num"]), float(r["tce_period"])))

def match_tce(kepid, period):
    best = None
    for pn, p in tces.get(kepid, []):
        for m in (1, 2, 0.5):
            d = abs(p - m * period) / period
            if d < 0.002 and (best is None or d < best[1]): best = (pn, d, m)
    return best

print("\n== DR25 KOI false positives with ExoMiner score >= 0.5 ==")
hits = []; nfp = nmatched = 0
with open(koi_fp) as f:
    for r in csv.DictReader(l for l in f if not l.startswith("#")):
        nfp += 1
        kid = int(r["kepid"]); per = float(r["koi_period"])
        m = match_tce(kid, per)
        if not m: continue
        s = sc.get((kid, m[0]))
        if not s: continue
        nmatched += 1
        if s["exominer_score"] is not None and s["exominer_score"] >= 0.5:
            hits.append((kid, r.get("kepoi_name",""), m[0], per, s["exominer_score"], s["original_label"]))
print(f"KOI FPs: {nfp}, matched to a scored TCE: {nmatched}, score>=0.5: {len(hits)}")
for h in sorted(hits, key=lambda x: -x[4]):
    print(f"kepid={h[0]} {h[1]} tce={h[2]} P={h[3]:.6f} score={h[4]:.4f} label={h[5]}")
with open(os.path.join(outdir, "koi_fp_exominer_ge0.5.csv"), "w", newline="") as f:
    w = csv.writer(f); w.writerow(["kepid","kepoi_name","tce_plnt_num","koi_period","exominer_score","original_label"]); w.writerows(hits)

print("\n== Specific targets ==")
for k in TARGETS:
    rs = bykep.get(k, [])
    allt = sorted(tces.get(k, []))
    print(f"KIC {k}: DR25 TCEs {allt}")
    if not rs: print("   no ExoMiner row")
    for r in sorted(rs, key=lambda r: r["tce_plnt_num"]):
        print(f"   tce {r['tce_plnt_num']} P={r['tce_period']} label={r['original_label']} exominer={r['exominer_score']} exominer_tce={r['exominer_tce_score']}")
