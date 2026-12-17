#!/usr/bin/env python3
"""Deeper checks on K2 signals of interest (run where the network is open, e.g. GitHub Actions).

  gaia      Gaia DR3 sources within 30" (K2 pixels are 4"): brightest neighbour and whether it is bright enough
            to make the dip if it were fully eclipsed (10^(-0.4 dG) >= depth), plus RUWE of the target.
            ESA archive (async TAP with upload), then GAVO's copy (gaia.dr3lite).
  k2lists   Kruse et al. 2019 (J/ApJS/244/11) and Zink et al. 2021 (J/AJ/162/259) candidate tables, whole tables
            from any VizieR mirror, matched by EPIC id.
  papers    SIMBAD bibliography count; arXiv, OpenAlex and Semantic Scholar searches for "EPIC N";
            ExoFOP K2 target page (candidate names, follow-up files).
Input TSV: epic, ra, dec, P, depth (ppm). Output: <out>/deepcheck.tsv and <out>/raw/.
"""
import argparse, csv, io, json, math, os, re, sys, time, urllib.parse, urllib.request
from concurrent.futures import ThreadPoolExecutor

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from k2_xmatch import get  # noqa: E402
from k2_xmatch2 import votable, tap_upload  # noqa: E402

UA = {"User-Agent": "k2-deepcheck/1.0 (research script)"}
VIZ = ["https://vizier.cfa.harvard.edu", "https://vizier.idia.ac.za", "https://vizier.iucaa.in", "https://vizier.china-vo.org",
       "https://vizier.inasan.ru", "https://vizier.cds.unistra.fr", "https://vizier.u-strasbg.fr"]
SIMBAD = ["https://simbad.cfa.harvard.edu/simbad/sim-tap/sync", "https://simbad.harvard.edu/simbad/sim-tap/sync",
          "https://simbad.cds.unistra.fr/simbad/sim-tap/sync"]


def log(*a):
    print(*a, flush=True)


def esa_async(adql, vot, timeout=900):
    b = "----k2deep"
    parts = [("REQUEST", "doQuery"), ("LANG", "ADQL"), ("FORMAT", "csv"), ("PHASE", "RUN"), ("QUERY", adql), ("UPLOAD", "t,param:t")]
    body = "".join(f'--{b}\r\nContent-Disposition: form-data; name="{k}"\r\n\r\n{v}\r\n' for k, v in parts)
    body += f'--{b}\r\nContent-Disposition: form-data; name="t"; filename="t.xml"\r\nContent-Type: text/xml\r\n\r\n{vot}\r\n--{b}--\r\n'

    class NoRedir(urllib.request.HTTPRedirectHandler):
        def redirect_request(self, *a, **k):
            return None
    op = urllib.request.build_opener(NoRedir)
    req = urllib.request.Request("https://gea.esac.esa.int/tap-server/tap/async", data=body.encode(),
                                 headers={**UA, "Content-Type": f"multipart/form-data; boundary={b}"})
    try:
        r = op.open(req, timeout=120); job = r.headers.get("Location") or r.geturl()
    except urllib.error.HTTPError as e:  # 303 See Other carries the job URL
        job = e.headers.get("Location")
        if not job:
            raise
    log("ESA async job", job)
    t0 = time.time()
    while time.time() - t0 < timeout:
        ph = get(job + "/phase", timeout=60).strip()
        if ph == "COMPLETED":
            return get(job + "/results/result", timeout=300)
        if ph in ("ERROR", "ABORTED"):
            raise RuntimeError("ESA job " + ph + ": " + get(job + "/error", timeout=60)[:300])
        time.sleep(10)
    raise RuntimeError("ESA job did not finish")


def gaia(rows, out):
    vot = votable(rows)
    q = ("SELECT t.epic, g.source_id, g.phot_g_mean_mag, g.ruwe, "
         "DISTANCE(POINT('ICRS', g.ra, g.dec), POINT('ICRS', t.ra, t.dec))*3600 AS d "
         "FROM gaiadr3.gaia_source AS g JOIN tap_upload.t AS t "
         "ON 1=CONTAINS(POINT('ICRS', g.ra, g.dec), CIRCLE('ICRS', t.ra, t.dec, 30/3600.))")
    for name, fn in (("ESA async", lambda: esa_async(q, vot)),
                     ("GAVO", lambda: tap_upload("https://dc.g-vo.org/tap/sync", q.replace("gaiadr3.gaia_source", "gaia.dr3lite"), vot, timeout=300))):
        t = time.time()
        try:
            txt = fn(); open(f"{out}/raw/gaia_{name.split()[0]}.csv", "w").write(txt)
            res = {}
            for r in csv.DictReader(io.StringIO(txt)):
                res.setdefault(str(r["epic"]).strip(), []).append(r)
            log("Gaia ok via", name, len(res), "stars,", round(time.time() - t), "s")
            return res, name
        except Exception as ex:  # noqa: BLE001
            log("Gaia failed via", name, str(ex)[:300])
    return None, None


def k2lists(out):
    """Whole Kruse 2019 and Zink 2021 tables; returns {name: {epic: [row text]}}."""
    res = {}
    for name, src in (("kruse2019", "J/ApJS/244/11"), ("zink2021", "J/AJ/162/259")):
        for base in VIZ:
            t = time.time()
            try:
                q = {"-source": src, "-out.all": "", "-out.max": "unlimited", "-oc.form": "dec"}
                txt = get(base + "/viz-bin/asu-tsv?" + urllib.parse.urlencode(q), timeout=180, tries=1)
                if "EPIC" not in txt and "epic" not in txt.lower():
                    raise RuntimeError("no EPIC column in answer: " + txt[:200])
                open(f"{out}/raw/{name}.tsv", "w").write(txt)
                by = {}
                for line in txt.splitlines():
                    if line.startswith("#") or not line.strip():
                        continue
                    for m in re.findall(r"\b(2\d{8})\b", line):
                        by.setdefault(m, []).append(line.strip()[:300])
                res[name] = by
                log(name, "ok via", base, len(by), "EPIC ids,", round(time.time() - t), "s")
                break
            except Exception as ex:  # noqa: BLE001
                log(name, "failed via", base, str(ex)[:200])
    return res


def simbad_refs(rows, out):
    vot = votable(rows)
    q = ("SELECT t.epic, b.main_id, COUNT(h.oidbibref) AS nref FROM basic AS b "
         "JOIN TAP_UPLOAD.t AS t ON 1=CONTAINS(POINT('ICRS', b.ra, b.dec), CIRCLE('ICRS', t.ra, t.dec, 5/3600.)) "
         "LEFT OUTER JOIN has_ref AS h ON h.oidref = b.oid GROUP BY t.epic, b.main_id")   # has_ref.oidref is the object (DeepSeek audit 2026-12-17; was oidbibref)
    for url in SIMBAD:
        try:
            txt = tap_upload(url, q, vot, timeout=180); open(f"{out}/raw/simbad_refs.csv", "w").write(txt)
            res = {}
            for r in csv.DictReader(io.StringIO(txt)):
                res.setdefault(str(r["epic"]).strip(), []).append(f"{r['main_id']}:{r['nref']}")
            log("SIMBAD refs ok via", url, len(res)); return res
        except Exception as ex:  # noqa: BLE001
            log("SIMBAD refs failed via", url, str(ex)[:200])
    return None


def papers(e):
    o = {}
    name = f"EPIC {e}"
    try:
        x = get("http://export.arxiv.org/api/query?" + urllib.parse.urlencode(
            {"search_query": f'all:"{name}"', "max_results": 10}), timeout=40, tries=2)
        ids = re.findall(r"<id>http://arxiv.org/abs/([^<]+)</id>", x)
        o["arxiv"] = ";".join(ids) or "-"
    except Exception as ex:  # noqa: BLE001
        o["arxiv"] = "err " + str(ex)[:60]
    try:
        j = json.loads(get("https://api.openalex.org/works?" + urllib.parse.urlencode(
            {"search": f'"{name}"', "per-page": 10, "select": "id,title,publication_year,doi"}), timeout=40, tries=2))
        o["openalex"] = ";".join(f"{w.get('publication_year')} {(w.get('title') or '')[:70]}" for w in j.get("results", [])) or "-"
        o["openalex_n"] = str(j.get("meta", {}).get("count", ""))
    except Exception as ex:  # noqa: BLE001
        o["openalex"] = "err " + str(ex)[:60]
    try:
        j = json.loads(get("https://api.semanticscholar.org/graph/v1/snippet/search?" + urllib.parse.urlencode(
            {"query": f'"{name}"', "limit": 10}), timeout=40, tries=2))
        hits = []
        for d in j.get("data", []):
            txt = (d.get("snippet") or {}).get("text", "")
            if str(e) in txt:
                hits.append(((d.get("paper") or {}).get("title") or "")[:70])
        o["s2"] = ";".join(hits) or "-"
    except Exception as ex:  # noqa: BLE001
        o["s2"] = "err " + str(ex)[:60]
    try:
        h = get(f"https://exofop.ipac.caltech.edu/k2/edit_target.php?id={e}", timeout=40, tries=2)
        cands = sorted(set(re.findall(rf"\b{e}\.0\d\b", h)))
        disp = sorted(set(re.findall(r"(Planet Candidate|Confirmed Planet|False Positive|Eclipsing Binary)", h)))
        files = len(re.findall(r"download_file", h))
        o["exofop_k2"] = (",".join(cands) or "-") + (" " + ",".join(disp) if disp else "") + f" files={files}"
    except Exception as ex:  # noqa: BLE001
        o["exofop_k2"] = "err " + str(ex)[:60]
    return o


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("inp"); ap.add_argument("--out", default="deep")
    a = ap.parse_args(); os.makedirs(f"{a.out}/raw", exist_ok=True)
    rows = list(csv.DictReader(open(a.inp), delimiter="\t"))
    G, gsrc = gaia(rows, a.out)
    L = k2lists(a.out)
    S = simbad_refs(rows, a.out)
    with ThreadPoolExecutor(4) as ex:
        P = dict(zip([r["epic"] for r in rows], ex.map(papers, [r["epic"] for r in rows])))
    json.dump(P, open(f"{a.out}/raw/papers.json", "w"), indent=1)
    cols = ["epic", "P", "depth", "gaia_src", "gaia_G", "ruwe", "n_nb30", "bright_nb", "nb_can_mimic", "kruse2019", "zink2021",
            "simbad_refs", "arxiv", "openalex_n", "openalex", "s2", "exofop_k2"]
    w = csv.writer(open(f"{a.out}/deepcheck.tsv", "w"), delimiter="\t"); w.writerow(cols)
    for r in rows:
        e, depth = r["epic"], float(r["depth"] or 0)
        o = {"epic": e, "P": r["P"], "depth": r["depth"]}
        if G is None:
            o["gaia_src"] = "err"
        else:
            o["gaia_src"] = gsrc
            m = sorted([x for x in G.get(e, []) if x.get("phot_g_mean_mag")], key=lambda x: float(x["d"]))
            if m:
                tgt = min(m[:3], key=lambda x: float(x["phot_g_mean_mag"])) if float(m[0]["d"]) > 2 else m[0]
                g0 = float(tgt["phot_g_mean_mag"]); o["gaia_G"] = f"{g0:.2f}"; o["ruwe"] = tgt.get("ruwe", "")
                nb = [x for x in m if x is not tgt]
                o["n_nb30"] = str(len(nb))
                if nb:
                    b = min(nb, key=lambda x: float(x["phot_g_mean_mag"]))
                    dG = float(b["phot_g_mean_mag"]) - g0
                    o["bright_nb"] = f"dG={dG:.1f}@{float(b['d']):.1f}\""
                    # can any neighbour within 20" make the dip if fully eclipsed?
                    can = [x for x in nb if float(x["d"]) <= 20 and 10 ** (-0.4 * (float(x["phot_g_mean_mag"]) - g0)) * 1e6 >= depth]
                    o["nb_can_mimic"] = ";".join(f"dG={float(x['phot_g_mean_mag']) - g0:.1f}@{float(x['d']):.1f}\"" for x in can) or "no"
                else:
                    o["bright_nb"] = "-"; o["nb_can_mimic"] = "no"
            else:
                o["gaia_G"] = "-"
        for k in ("kruse2019", "zink2021"):
            o[k] = ("; ".join(L[k].get(e, [])) or "-")[:400] if k in L else "err"
        o["simbad_refs"] = ",".join(S.get(e, [])) or "-" if S is not None else "err"
        o.update(P.get(e, {}))
        w.writerow([o.get(c, "") for c in cols])
    log("wrote", len(rows), "rows")


if __name__ == "__main__":
    main()
