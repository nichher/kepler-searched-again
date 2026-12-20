#!/usr/bin/env python3
"""Merge the per-duration NASA-TPS results of the Vast run (artifact vastcpu-results) into the nasa-results layout.
usage: ntps_merge.py ART_DIR OUT_DIR [--queue data/vastcpu/ntps_queue.txt] [--allow-subset]
 reads  ART_DIR/m/*/out/ntps-dDUR/stars/KIC.txt  (nasa_star.sh with KR_TPS_SEARCH_DURATIONS=DUR: full 14-duration front end,
        search of DUR only; one 'nasa' line, status partial...durations-split, 'check Haircut: ...' line if TPS cut any)
 keeps  OUT_DIR/dur/ntps-dDUR/KIC.txt (accumulated over runs; first complete one wins)
 writes OUT_DIR/stars/KIC.txt (the nasa-results format: status line, 14 'nasa' lines ascending by duration, 'nasatce', 'star' line)
        for every star with all 14 durations, and OUT_DIR/missing_queue.txt (jobs still to run, queue format) for the rest.
The only 'why' accepted on a per-duration status line is durations-split; any other (nonfinite-field, skipped-duration, no-done-marker...) = job
counts as missing. Pieces of the old split mode (KR_TPS_DURATIONS, why durations-subset, before 2026-12-20) are refused unless --allow-subset:
their positive-outlier haircut came from their own duration, not 1.5 h as in a full run, so for stars with a haircut they are not full-run
pieces. All 14 pieces of a star must report the same haircut (they share one front end); otherwise the star is not merged.
"""
import argparse, glob, os, re, shutil, sys
DURS = [1.5, 2.0, 2.5, 3.0, 3.5, 4.5, 5.0, 6.0, 7.5, 9.0, 10.5, 12.0, 12.5, 15.0]
ap = argparse.ArgumentParser(); ap.add_argument("art"); ap.add_argument("out")
ap.add_argument("--queue", default="data/vastcpu/ntps_queue.txt")
ap.add_argument("--allow-subset", action="store_true", help="also accept old-mode pieces (why durations-subset; not full-run equivalent)")
a = ap.parse_args()
WHYS = {"durations-split"} | ({"durations-subset"} if a.allow_subset else set())
os.makedirs(f"{a.out}/stars", exist_ok=True)
tok = lambda d: "d%g" % d
FIN = r"-?[0-9.eE+-]+"
for p in glob.glob(f"{a.art}/m/*/out/ntps-d*/stars/*.txt"):
    d = os.path.basename(os.path.dirname(os.path.dirname(p))); kic = os.path.basename(p)[:-4]
    t = open(p).read().splitlines()
    st = t[0].split() if t else []
    nas = [l.split() for l in t if l.startswith("nasa ")]
    why = re.search(r"why (\S+)", t[0]).group(1) if t and "why " in t[0] else ""
    ok = (len(st) > 2 and st[2] == "partial" and why in WHYS and len(nas) == 1
          and all(re.fullmatch(FIN, x) for x in nas[0][3:7]) and float(nas[0][3]) != -1)
    if not ok: print(f"skip {p}: {t[0][:140] if t else 'empty'}", file=sys.stderr); continue
    dst = f"{a.out}/dur/{d}/{kic}.txt"
    if not os.path.exists(dst): os.makedirs(os.path.dirname(dst), exist_ok=True); shutil.copy(p, dst)
stars = []
for l in open(a.queue):
    f = l.split()
    if f and not f[0].startswith("#") and int(f[4]) not in stars: stars.append(int(f[4]))
missing = []
for kic in stars:
    rows = {}; ss = 0.0; dl = 0.0; tps = 0.0; hc = set()
    for d in DURS:
        p = f"{a.out}/dur/ntps-{tok(d)}/{kic}.txt"
        if not os.path.exists(p): missing.append(f"ntps-{kic}-{tok(d)} ntps ntps {tok(d)} {kic}"); continue
        t = open(p).read().splitlines()
        rows[d] = [l for l in t if l.startswith("nasa ")][0]
        hc.add(" ".join(l.split()[1:]) if (l := next((x for x in t if x.startswith("check Haircut")), None)) else "none")
        m = re.search(r"download (\S+) tps (\S+)", t[0]); dl = max(dl, float(m.group(1))); tps += float(m.group(2))
        ss += sum(float(l.split()[4]) for l in t if l.startswith("star "))
    if len(rows) < len(DURS): print(f"{kic}: {len(rows)}/14 durations", file=sys.stderr); continue
    if len(hc) > 1: print(f"{kic}: pieces disagree on the haircut ({sorted(hc)}): not merged", file=sys.stderr); continue
    body = [rows[d] for d in DURS]
    cands = [l.split() for l in body if float(l.split()[6]) == 1]
    out = [f"status {kic} ok download {dl:.1f} tps {tps:.1f} | folds 0 fallbacks 0 | files ? rss_mb octave ? | split by duration (14 jobs, summed core-seconds), merged by scripts/ntps_merge.py"]
    out += body
    if cands:
        b = max(cands, key=lambda f: float(f[3]))
        out.append(f"nasatce {kic} {b[2]} {b[3]} {b[4]} {b[5]}")
    out.append(f"star {kic} ok search_s {ss:.1f} folds 0 gpu_fold_s 0.00 fallbacks 0")
    if hc != {"none"}: out.append("check " + hc.pop())
    open(f"{a.out}/stars/{kic}.txt", "w").write("\n".join(out) + "\n"); print(f"{kic}: complete (core-hours {tps/3600:.1f})")
open(f"{a.out}/missing_queue.txt", "w").write("\n".join(missing) + ("\n" if missing else ""))
print(f"missing jobs: {len(missing)}")
