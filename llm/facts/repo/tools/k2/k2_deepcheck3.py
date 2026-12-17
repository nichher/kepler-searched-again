#!/usr/bin/env python3
"""Third deep check: Zink 2021 candidate table (VizieR table1 on several mirrors, then the journal's
machine-readable table), SIMBAD reference counts written as they come, ExoFOP address forms.
Usage: k2_deepcheck3.py deep_in.tsv --out DIR"""
import csv, os, re, sys, time, urllib.parse, urllib.request
def get(url, timeout=90):
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 k2-deepcheck/1.0"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read().decode("utf-8", "replace")
inp, out = sys.argv[1], sys.argv[sys.argv.index("--out") + 1]
os.makedirs(out, exist_ok=True)
epics = [r["epic"] for r in csv.DictReader(open(inp), delimiter="\t")]
log = open(out + "/zink_matches.txt", "w")
got = False
srcs = [f"{m}/viz-bin/asu-tsv?" + urllib.parse.urlencode({"-source": "J/AJ/162/259/table1", "-out.all": "", "-out.max": "unlimited"})
        for m in ("https://vizier.cfa.harvard.edu", "https://vizier.idia.ac.za", "https://vizier.cds.unistra.fr", "https://vizier.u-strasbg.fr",
                  "https://vizier.china-vo.org", "https://vizier.inasan.ru", "https://vizier.iucaa.in")]
srcs += ["https://cdsarc.cds.unistra.fr/ftp/J/AJ/162/259/table1.dat", "https://cdsarc.u-strasbg.fr/ftp/J/AJ/162/259/table1.dat",
         "https://content.cld.iop.org/journals/1538-3881/162/6/259/revision1/ajac2309t1_mrt.txt"]
for attempt in range(3):
    for s in srcs:
        try:
            txt = get(s)
            ids = set(re.findall(r"\b(2\d{8})\b", txt))
            print("zink table1", len(ids), "EPIC ids via", s[:70], flush=True)
            if len(ids) < 300: continue
            open(out + "/zink2021_table1.txt", "w").write(txt)
            for line in txt.splitlines():
                for e in set(re.findall(r"\b(2\d{8})\b", line)) & set(epics):
                    log.write(e + "\t" + re.sub(r"\s+", " ", line)[:160] + "\n")
            got = True; break
        except Exception as ex:
            print("zink table1 failed via", s[:70], ex, flush=True)
    if got: break
    time.sleep(60)
log.close()
print("zink done:", got, open(out + "/zink_matches.txt").read().count("\n"), "matching lines", flush=True)
with open(out + "/simbad.tsv", "w") as f:
    for e in epics:
        q = f"select b.main_id, b.otype, count(h.oidbibref) as n from ident i join basic b on i.oidref=b.oid left join has_ref h on h.oidref=b.oid where i.id='EPIC {e}' group by b.main_id, b.otype"
        v = "err"
        for url in ("https://simbad.cfa.harvard.edu/simbad/sim-tap/sync", "https://simbad.u-strasbg.fr/simbad/sim-tap/sync"):
            try:
                txt = get(url + "?" + urllib.parse.urlencode({"request": "doQuery", "lang": "adql", "format": "tsv", "query": q}), timeout=40)
                v = " ".join(txt.strip().splitlines()[1:])[:120] or "not in SIMBAD"; break
            except Exception as ex:
                v = "err " + str(ex)[:40]
        f.write(e + "\t" + v + "\n"); f.flush()
print("simbad done", flush=True)
for form in ("https://exofop.ipac.caltech.edu/k2/edit_target.php?id={}", "https://exofop.ipac.caltech.edu/tess/target.php?id=EPIC%20{}",
             "https://exofop.ipac.caltech.edu/k2/target.php?id={}"):
    try:
        t = get(form.format(epics[0]), timeout=40); print("ExoFOP ok", form, len(t), flush=True)
    except Exception as ex:
        print("ExoFOP failed", form, ex, flush=True)
