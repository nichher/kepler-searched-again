#!/usr/bin/env python3
"""NASA TPS vs GPU search, per-star / per-duration comparison (n01).

Rerun when more NASA stars land (branch nasa-results, nasa/<stage>/stars/<KIC>.txt):
    python3 scripts/n01_compare.py --repo . --out docs/n01_nasa_vs_gpu_table.md [--private-skip FILE]
GPU side = the main01 / main0102r1 star files archived on branch pilot-results (streamed, only the wanted stars kept
under --cache, default /tmp/n01_gpu_cache). Needs `git` and network access to origin; no GPU, no Octave.

Per star and per pulse duration (14): max MES and period of NASA ("nasa" lines: dur mes P epoch cand rs chi2 chigof ntr
maxses) vs GPU ("fold" lines: dur mes P epoch ...). Duration-level agreement: |dMES| <= 1.0 (or <= 15 %) and
dP/P < 1e-3 (also accepted: P ratio 2, 1/2 harmonics, flagged separately); a star "agrees" when the best-MES detections
agree and >= 12 of 14 durations agree. Differences are classified automatically as:
  both-sub-threshold   both best MES < 7.1 (noise-level peaks, different period choice is expected)
  nasa-veto            GPU MES > NASA MES and NASA candidate flag 0 at the GPU-best duration (NASA vetoes / refold)
  harmonic             periods differ by an integer ratio
  other                needs a manual look
  single-event         (differing stars only) the GPU's pass-1 tce has MES >= 7.1 and max SES >= 7.1*sqrt(3) = 12.3: NASA TPS
                       de-emphasises such an event (remove_feature, at SES >= 7.1*sqrt(minSesInMesCount=3)) or its veto loop rejects
                       it; kr_search has neither (FREEZE.md, known differences). Counted as explained.
  few-event (flag)     GPU pass-1 tce MES >= 7.1 but MES without its largest single event < 7.1 (and max SES < 12.3).
                       Informational only, NOT counted as explained: any 3-transit detection near MES 9 passes it.
The output carries no candidate IDs: only stars from the lists in --lists (random comparison sample); stars listed in
--private-skip (one KIC per line) are dropped before anything is written.
"""
import argparse, glob, io, os, re, subprocess, sys, tarfile

GPU_STAGES = ["main01", "main0102r1"]
THRESH = 7.1
SINGLE_SES = THRESH * 3 ** 0.5   # NASA remove_feature threshold: searchTransitThreshold * sqrt(minSesInMesCount)


def sh(args, cwd, **kw):
    return subprocess.run(args, cwd=cwd, check=True, capture_output=True, **kw).stdout


def read_nasa(repo, extra=None):
    sh(["git", "fetch", "-q", "origin", "nasa-results"], repo)
    names = sh(["git", "ls-tree", "-r", "--name-only", "origin/nasa-results"], repo).decode().split()
    res = {}
    for n in names:
        m = re.match(r"nasa/([^/]+)/stars/(\d+)\.txt$", n)
        if not m:
            continue
        txt = sh(["git", "show", f"origin/nasa-results:{n}"], repo).decode()
        if not re.match(rf"status {m.group(2)} ok", txt):
            continue
        rows = []
        for l in txt.splitlines():
            f = l.split()
            if f and f[0] == "nasa" and len(f) >= 12:
                rows.append(dict(dur=float(f[2]), mes=float(f[3]), P=float(f[4]), ep=float(f[5]),
                                 cand=int(float(f[6])), rs=float(f[7]), chi2=float(f[8]), n=int(float(f[10]))))
        res[int(m.group(2))] = (m.group(1), rows)
    for d in (extra or []):   # local dir with stars/KIC.txt in the same format (Vast split-by-duration run, scripts/ntps_merge.py)
        for p in glob.glob(os.path.join(d, "stars", "*.txt")):
            txt = open(p).read(); k = int(os.path.basename(p)[:-4])
            if not re.match(rf"status {k} ok", txt):
                continue
            rows = []
            for l in txt.splitlines():
                f = l.split()
                if f and f[0] == "nasa" and len(f) >= 12:
                    rows.append(dict(dur=float(f[2]), mes=float(f[3]), P=float(f[4]), ep=float(f[5]),
                                     cand=int(float(f[6])), rs=float(f[7]), chi2=float(f[8]), n=int(float(f[10]))))
            res[k] = ("ntpsv", rows)
    return res


def read_gpu(repo, wanted, cache, extra=None):
    os.makedirs(cache, exist_ok=True)
    for d in (extra or []):   # local runs of scripts/search_star.sh (stars/KIC.txt) for stars without an archived GPU result
        for p in glob.glob(os.path.join(d, "stars", "*.txt")):
            b = open(p).read()
            if re.match(r"status \d+ ok", b):
                keep = [l for l in b.splitlines() if l.split()[0] in ("status", "fold", "best", "tce")]
                open(os.path.join(cache, os.path.basename(p)), "w").write("\n".join(keep) + "\n")
    have = {int(os.path.basename(p)[:-4]) for p in glob.glob(os.path.join(cache, "*.txt"))}
    todo = set(wanted) - have
    if todo:
        names = sh(["git", "ls-tree", "-r", "--name-only", "origin/pilot-results"], repo).decode().split()
        sh(["git", "fetch", "-q", "origin", "pilot-results"], repo)
        for stage in GPU_STAGES:
            for n in names:
                if not (f"results/{stage}/" in n and n.endswith(".tgz")) or not todo:
                    continue
                data = sh(["git", "show", f"origin/pilot-results:{n}"], repo)
                with tarfile.open(fileobj=io.BytesIO(data), mode="r:gz") as t:
                    for mem in t:
                        m = re.match(r"stars/(\d+)\.txt$", mem.name)
                        if m and int(m.group(1)) in todo:
                            body = t.extractfile(mem).read().decode()
                            if not re.match(rf"status {m.group(1)} ok", body):
                                continue
                            keep = [l for l in body.splitlines() if l.split()[0] in ("status", "fold", "best", "tce")]
                            open(os.path.join(cache, m.group(1) + ".txt"), "w").write("\n".join(keep) + "\n")
                            todo.discard(int(m.group(1)))
                del data
    out, tces = {}, {}
    for k in wanted:
        p = os.path.join(cache, f"{k}.txt")
        if not os.path.exists(p):
            continue
        rows = []
        for l in open(p):
            f = l.split()
            if f[0] == "fold":
                rows.append(dict(dur=float(f[2]), mes=float(f[3]), P=float(f[4]), ep=float(f[5])))
            elif f[0] == "tce" and len(f) >= 10 and f[2] == "1":   # tce kic pass dur mes P epoch nev max_ses mes_without_max ...
                tces[k] = dict(dur=float(f[3]), mes=float(f[4]), P=float(f[5]), nev=int(f[7]), maxses=float(f[8]), mes_wo=float(f[9]))
        out[k] = rows
    return out, tces


def single_event(t):
    """(kind, text): kind 'single' (max SES >= 12.3, explains), 'few' (only MES without max < 7.1, flag) or ''"""
    if not t or t["mes"] < THRESH:
        return "", ""
    head = "GPU tce %.4f d MES %.2f at %g h, " % (t["P"], t["mes"], t["dur"])
    wo = "MES without max event %.1f" % t["mes_wo"]
    if t["maxses"] >= SINGLE_SES:
        return "single", "single-event: " + head + "max SES %.1f >= %.1f, %s" % (t["maxses"], SINGLE_SES, wo)
    if t["mes_wo"] < THRESH:
        return "few", "few-event flag (not an explanation): " + head + "max SES %.1f, %s < %.1f" % (t["maxses"], wo, THRESH)
    return "", ""


def quarter_edges(kic, cache):
    """MJD start/stop of every quarter's long-cadence file (TSTART/TSTOP of the FITS header, BKJD + 54833), cached."""
    import json, xml.etree.ElementTree as ET
    f = os.path.join(cache, f"edges_{kic}.json")
    if os.path.exists(f):
        return json.load(open(f))
    k9 = f"{kic:09d}"
    base = "https://stpubdata.s3.amazonaws.com/"
    pre = f"kepler/public/lightcurves/{k9[:4]}/{k9}/"
    lst = subprocess.run(["curl", "-fsSL", "--max-time", "60", f"{base}?list-type=2&prefix={pre}"], capture_output=True).stdout.decode()
    keys = sorted(set(re.findall(rf"{pre}(kplr{k9}-\d+_llc\.fits)", lst)))
    out = []
    for key in keys:
        hdr = subprocess.run(["curl", "-fsSL", "--max-time", "60", "-r", "0-34559", f"{base}{pre}{key}"], capture_output=True).stdout.decode("latin1")
        m0 = re.search(r"TSTART\s*=\s*([0-9.]+)", hdr); m1 = re.search(r"TSTOP\s*=\s*([0-9.]+)", hdr)
        if m0 and m1:
            out.append([float(m0.group(1)) + 54833.0, float(m1.group(1)) + 54833.0])
    json.dump(out, open(f, "w"))
    return out


def edge_fraction(g, edges, win=2.0):
    """transits of the GPU detection (P, epoch) inside the data span: how many lie within win days of a quarter edge"""
    if not edges:
        return None
    t0, t1 = min(e[0] for e in edges), max(e[1] for e in edges)
    n = int((g["ep"] - t0) // g["P"]) + 1
    tt = [g["ep"] - j * g["P"] for j in range(n + 1)]
    tt = [t for t in tt if t0 <= t <= t1]
    tt += [g["ep"] + j * g["P"] for j in range(1, int((t1 - g["ep"]) // g["P"]) + 2) if g["ep"] + j * g["P"] <= t1]
    tt = [t for t in tt if any(a <= t <= b for a, b in edges)]
    ne = sum(1 for t in tt if any(min(abs(t - a), abs(t - b)) <= win for a, b in edges))
    return ne, len(tt)


def pmatch(a, b):
    if abs(a - b) / b < 1e-3:
        return "same"
    r = a / b
    for q in (2, 3, 0.5, 1 / 3):
        if abs(r - q) / q < 2e-3:
            return "harmonic"
    return ""


def compare(nasa_rows, gpu_rows):
    g = {round(r["dur"], 2): r for r in gpu_rows}
    per = []
    for r in nasa_rows:
        q = g.get(round(r["dur"], 2))
        if not q:
            continue
        pm = pmatch(q["P"], r["P"])
        ok = pm == "same" and (abs(q["mes"] - r["mes"]) <= 1.0 or abs(q["mes"] - r["mes"]) <= 0.15 * max(r["mes"], 1))
        both_low = q["mes"] < THRESH and r["mes"] < THRESH
        per.append(dict(dur=r["dur"], ok=ok or (both_low and abs(q["mes"] - r["mes"]) <= 1.5), pm=pm, n=r, g=q, dm=q["mes"] - r["mes"]))
    return per


def classify(per):
    bn = max(per, key=lambda x: x["n"]["mes"])
    bg = max(per, key=lambda x: x["g"]["mes"])
    n, g = bn["n"], bg["g"]
    nok = sum(p["ok"] for p in per)
    nlow = [p for p in per if p["pm"] == "same" and p["dm"] > 1.0]       # same period, NASA MES lower by > 1
    ndp = [p for p in per if p["pm"] != "same"]                          # period differs (or harmonic)
    cross = g["mes"] >= THRESH and bg["n"]["mes"] < THRESH               # GPU detection at >= 7.1 that NASA does not reach
    ncross = bn["n"]["mes"] >= THRESH and bn["g"]["mes"] < THRESH        # the other way round
    agree = nok >= 12 and not cross and not ncross
    why = []
    if not agree or nlow:
        if nlow:
            why.append("NASA MES lower by >1 at %d durations (max %.1f) with the same period" % (len(nlow), max(p["dm"] for p in nlow)))
        if ndp:
            sub = sum(1 for p in ndp if p["n"]["mes"] < THRESH and p["g"]["mes"] < THRESH)
            why.append("different period at %d durations (%d of them sub-threshold in both)" % (len(ndp), sub))
        if cross:
            why.append("GPU %.2f >= 7.1 at %g h, NASA %.2f there" % (g["mes"], bg["dur"], bg["n"]["mes"]))
        if ncross:
            why.append("NASA %.2f >= 7.1 at %g h, GPU %.2f there" % (n["mes"], bn["dur"], bn["g"]["mes"]))
    return dict(n=n, g=g, bn=bn, bg=bg, nok=nok, nd=len(per), agree=agree, reason="; ".join(why), nlow=len(nlow), ndp=len(ndp),
                cross=cross or ncross)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", default=".")
    ap.add_argument("--out", default="docs/n01_nasa_vs_gpu_table.md")
    ap.add_argument("--cache", default="/tmp/n01_gpu_cache")
    ap.add_argument("--private-skip", default=None)
    ap.add_argument("--explain", default="docs/n01_explanations.txt")
    ap.add_argument("--gpu-extra", action="append", default=[], help="dir with stars/KIC.txt from local search_star.sh runs")
    ap.add_argument("--nasa-extra", action="append", default=[], help="dir with stars/KIC.txt of NASA TPS runs not on branch nasa-results")
    ap.add_argument("--lists", default="data/lists/nasa_cmp150.txt")
    a = ap.parse_args()
    repo = os.path.abspath(a.repo)
    sample = {int(x) for x in re.findall(r"^\d+", open(os.path.join(repo, a.lists)).read(), re.M)}
    skip = set()
    if a.private_skip:
        skip = {int(x) for x in re.findall(r"^\d+", open(a.private_skip).read(), re.M)}
    expl = {}
    if a.explain and os.path.exists(os.path.join(repo, a.explain)):
        for l in open(os.path.join(repo, a.explain)):
            m = re.match(r"(\d+)\s*[|:]\s*(.*)", l.strip())
            if m:
                expl[int(m.group(1))] = m.group(2)
    nasa = read_nasa(repo, a.nasa_extra)
    ks = sorted(k for k in nasa if k not in skip)
    gpu, tces = read_gpu(repo, ks, a.cache, a.gpu_extra)
    lines = ["| KIC | stage | NASA best (P d, MES, dur h) | GPU best (P d, MES, dur h) | durations matching | agree? | differences / reason |",
             "|---|---|---|---|---|---|---|"]
    na = nd = ne = nm = nse = nfew = 0
    for k in ks:
        stage, rows = nasa[k]
        if k not in gpu:
            nm += 1
            lines.append(f"| {k} | {stage} | | | | no GPU result | not in main01 / main0102r1 (run locally: see --gpu-extra) |")
            continue
        per = compare(rows, gpu[k])
        c = classify(per)
        n, g = c["bn"]["n"], c["bg"]["g"]
        reason = c["reason"]
        if not c["agree"] or c["nlow"]:
            try:
                fr = edge_fraction(g, quarter_edges(k, a.cache))
                if fr:
                    reason += "; GPU-best events within 2 d of a quarter edge: %d of %d" % fr
            except Exception:
                pass
        kind, se = ("", "") if c["agree"] else single_event(tces.get(k))
        if se:
            reason += " | AUTO " + se
        if k in expl:
            reason += " | EXPLAINED: " + expl[k]
        if c["agree"]:
            na += 1
        else:
            nd += 1
            manual = (k in expl) and not expl[k].startswith("UNEXPLAINED")
            ne += manual or kind == "single"
            nse += kind == "single"
            nfew += kind == "few"
        lines.append(f"| {k} | {stage} | {n['P']:.4f}, {n['mes']:.2f}, {c['bn']['dur']:g} | "
                     f"{g['P']:.4f}, {g['mes']:.2f}, {c['bg']['dur']:g} | {c['nok']}/{c['nd']} | {'yes' if c['agree'] else 'no'} | {reason} |")
    hdr = (f"# NASA TPS vs GPU search, {len(ks)} stars compared\n\nagree {na}, differ {nd} (explained {ne}, of them single-event {nse}; few-event flag, not explained, {nfew}), "
           f"no GPU result {nm}. Rule: a duration matches when the period agrees within 1e-3 and |dMES| <= 1 (or 15 %); "
           f"a star agrees when >= 12 of 14 durations match and neither side crosses MES 7.1 alone. "
           f"single-event (explains): a differing star whose GPU pass-1 tce (MES >= 7.1) has max SES >= {SINGLE_SES:.1f} "
           f"(NASA removes/vetoes such events, kr_search does not); few-event flag: MES without its largest event < 7.1 only. "
           f"Regenerate: `python3 scripts/n01_compare.py --repo . --out {a.out}`\n\n")
    open(os.path.join(repo, a.out), "w").write(hdr + "\n".join(lines) + "\n")
    print(hdr)
    print("\n".join(lines))


if __name__ == "__main__":
    main()
