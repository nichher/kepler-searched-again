#!/usr/bin/env python3
"""Second deep check for the K2 signals of interest (free, runs on GitHub Actions).
1. NASA Exoplanet Archive k2pandc (every K2 candidate and disposition, all papers).
2. Zink 2021 candidate tables (the first pass only got the per-star CDPP table).
3. SIMBAD reference counts, with retries and backoff.
4. Semantic Scholar full-text snippets, slow and with retries.
5. ExoFOP K2 page under a few address forms (first pass got 404).
Usage: k2_deepcheck2.py deep_in.tsv --out DIR"""
import csv, json, os, re, sys, time, urllib.parse, urllib.request

def get(url, data=None, timeout=120, tries=4, wait=20):
    last = None
    for i in range(tries):
        try:
            req = urllib.request.Request(url, data=data, headers={"User-Agent": "k2-deepcheck/1.0"})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read().decode("utf-8", "replace")
        except Exception as ex:
            last = ex
            code = getattr(ex, "code", None)
            if code in (400, 404):
                break
            time.sleep(wait * (i + 1))
    raise last

inp, out = sys.argv[1], sys.argv[sys.argv.index("--out") + 1]
os.makedirs(out + "/raw", exist_ok=True)
stars = [r for r in csv.DictReader(open(inp), delimiter="\t")]
epics = [r["epic"] for r in stars]
res = {e: {"epic": e} for e in epics}

# 1. k2pandc
t = time.time()
try:
    q = "select * from k2pandc"
    txt = get("https://exoplanetarchive.ipac.caltech.edu/TAP/sync?" + urllib.parse.urlencode({"query": q, "format": "csv"}), timeout=300)
    open(out + "/raw/k2pandc.csv", "w").write(txt)
    rows = list(csv.DictReader(txt.splitlines()))
    print(f"k2pandc ok {len(rows)} rows, {time.time()-t:.0f} s", flush=True)
    for r in rows:
        line = ",".join(str(v) for v in r.values())
        for e in set(re.findall(r"\b(2\d{8})\b", line)) & set(epics):
            res[e].setdefault("k2pandc", []).append(
                f"{r.get('pl_name') or r.get('epic_candname')}|{r.get('disposition')}|{r.get('disp_refname','')[:40]}|P={r.get('pl_orbper')}")
except Exception as ex:
    print("k2pandc failed", ex, flush=True)
    for e in epics: res[e]["k2pandc"] = ["err"]

# 2. Zink 2021 tables other than the CDPP table
mirrors = ["https://vizier.cfa.harvard.edu", "https://vizier.idia.ac.za", "https://vizier.iucaa.in", "https://vizier.cds.unistra.fr"]
for cat, tag in (("J/AJ/162/259", "zink2021"), ("J/AJ/163/179", "zink2022")):
    readme = None
    for m in mirrors:
        try:
            readme = get(f"{m}/ftp/cats/{cat}/ReadMe", timeout=90, tries=2, wait=10); break
        except Exception as ex:
            print(tag, "ReadMe failed via", m, ex, flush=True)
    tables = sorted(set(re.findall(r"^(table\w*|tablea\w*)\.dat", readme or "", re.M))) or ["table1", "table3", "table4", "table5"]
    print(tag, "tables", tables, ("title: " + re.search(r"^.*\n", readme).group(0).strip()) if readme else "", flush=True)
    for tb in tables:
        if tag == "zink2021" and tb == "table2": continue
        for m in mirrors:
            try:
                txt = get(f"{m}/viz-bin/asu-tsv?" + urllib.parse.urlencode({"-source": f"{cat}/{tb}", "-out.all": "", "-out.max": "unlimited"}), timeout=180, tries=2, wait=10)
                open(f"{out}/raw/{tag}_{tb}.tsv", "w").write(txt)
                ids = set(re.findall(r"\b(2\d{8})\b", txt))
                print(tag, tb, "ok via", m, len(ids), "EPIC ids", flush=True)
                for line in txt.splitlines():
                    for e in set(re.findall(r"\b(2\d{8})\b", line)) & set(epics):
                        res[e].setdefault(tag, []).append(tb + ":" + re.sub(r"\s+", " ", line)[:120])
                break
            except Exception as ex:
                print(tag, tb, "failed via", m, ex, flush=True)

# 3. SIMBAD references (one star at a time, slow)
for e in epics:
    for url in ("https://simbad.cfa.harvard.edu/simbad/sim-tap/sync", "https://simbad.u-strasbg.fr/simbad/sim-tap/sync"):
        q = f"select b.main_id, b.otype, count(h.oidbibref) as n from ident i join basic b on i.oidref=b.oid left join has_ref h on h.oidref=b.oid where i.id='EPIC {e}' group by b.main_id, b.otype"
        try:
            txt = get(url + "?" + urllib.parse.urlencode({"request": "doQuery", "lang": "adql", "format": "tsv", "query": q}), timeout=60, tries=3, wait=15)
            res[e]["simbad"] = " ".join(txt.strip().splitlines()[1:])[:120] or "not in SIMBAD"
            break
        except Exception as ex:
            res[e]["simbad"] = "err " + str(ex)[:50]
    time.sleep(1)
print("SIMBAD done:", sum(1 for e in epics if not res[e]["simbad"].startswith("err")), "of", len(epics), flush=True)

# 4. Semantic Scholar snippets, slow
for e in epics:
    try:
        j = json.loads(get("https://api.semanticscholar.org/graph/v1/snippet/search?" + urllib.parse.urlencode({"query": f"EPIC {e}", "limit": 5}), timeout=60, tries=5, wait=12))
        hits = [d for d in j.get("data", []) if e in json.dumps(d)]
        res[e]["s2"] = ";".join((d.get("paper", {}).get("title") or "")[:60] for d in hits) or "-"
    except Exception as ex:
        res[e]["s2"] = "err " + str(ex)[:50]
    time.sleep(4)
print("S2 done:", sum(1 for e in epics if not res[e]["s2"].startswith("err")), "of", len(epics), flush=True)

# 5. ExoFOP K2, try address forms on the first star, then use the one that works
forms = ["https://exofop.ipac.caltech.edu/k2/edit_target.php?id={}", "https://exofop.ipac.caltech.edu/k2/target.php?id={}",
         "https://exofop.ipac.caltech.edu/tess/target.php?id=EPIC%20{}&json", "https://exofop.ipac.caltech.edu/tess/target.php?id=EPIC+{}"]
good = None
for f in forms:
    try:
        txt = get(f.format(epics[0]), timeout=60, tries=1)
        print("ExoFOP form ok:", f, len(txt), flush=True); good = f; break
    except Exception as ex:
        print("ExoFOP form failed:", f, ex, flush=True)
for e in epics:
    if not good: res[e]["exofop"] = "unreachable"; continue
    try:
        txt = get(good.format(e), timeout=60, tries=2, wait=5)
        open(f"{out}/raw/exofop_{e}.html", "w").write(txt)
        cands = sorted(set(re.findall(r"EPIC\s*%s\.0\d" % e, txt) + re.findall(r"\b(K2-\d+\s*[b-h]?)\b", txt) + re.findall(r"\bTOI-\d+\.\d+", txt)))
        disp = sorted(set(w.upper() for w in re.findall(r"\b(false positive|planet candidate|confirmed planet|eclipsing binary|FP|PC|CP|KP)\b", txt, re.I)))
        res[e]["exofop"] = (" ".join(cands[:6]) or "-") + " | " + (",".join(disp[:6]) or "-")
    except Exception as ex:
        res[e]["exofop"] = "err " + str(ex)[:50]
    time.sleep(1)

cols = ["epic", "k2pandc", "zink2021", "zink2022", "simbad", "s2", "exofop"]
with open(out + "/deepcheck2.tsv", "w") as f:
    f.write("\t".join(cols) + "\n")
    for e in epics:
        f.write("\t".join((";".join(v) if isinstance(v := res[e].get(c, "-"), list) else str(v)) for c in cols) + "\n")
print("wrote", len(epics), "rows", flush=True)
