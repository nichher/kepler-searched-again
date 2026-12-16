#!/usr/bin/env python3
"""Cross-match K2 signals of interest with public catalogs, without CDS (its hosts do not answer from GitHub runners).

  SIMBAD   one TAP query with an uploaded star table, CfA mirror first (5")
  Gaia DR3 one TAP query with an uploaded star table at ESA's Gaia archive: sources within 12", RUWE,
           variability class (vari_classifier_result) and eclipsing-binary frequency (vari_eclipsing_binary)
  VSX      AAVSO's own API, one call per star in parallel (10")
  TOIs     ExoFOP list (21"); confirmed planets: NASA Exoplanet Archive pscomppars (10")

Input: TSV with epic, ra, dec, P, depth. Output: <out>/xmatch.tsv and <out>/raw/*.
"""
import argparse, csv, io, json, os, sys, time, urllib.parse, urllib.request
from concurrent.futures import ThreadPoolExecutor

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from k2_xmatch import get, load_tois, load_planets, sep  # noqa: E402

UA = {"User-Agent": "k2-xmatch/1.0 (research script)"}


def votable(rows):
    tr = "".join(f"<TR><TD>{r['epic']}</TD><TD>{r['ra']}</TD><TD>{r['dec']}</TD></TR>" for r in rows)
    return ('<?xml version="1.0"?><VOTABLE version="1.3" xmlns="http://www.ivoa.net/xml/VOTable/v1.3"><RESOURCE><TABLE>'
            '<FIELD name="epic" datatype="long"/><FIELD name="ra" datatype="double" unit="deg"/>'
            '<FIELD name="dec" datatype="double" unit="deg"/><DATA><TABLEDATA>' + tr +
            '</TABLEDATA></DATA></TABLE></RESOURCE></VOTABLE>')


def tap_upload(url, adql, vot, fmt="csv", timeout=180):
    b = "----k2xmatchboundary"
    parts = [("REQUEST", "doQuery"), ("LANG", "ADQL"), ("FORMAT", fmt), ("QUERY", adql), ("UPLOAD", "t,param:t")]
    body = "".join(f'--{b}\r\nContent-Disposition: form-data; name="{k}"\r\n\r\n{v}\r\n' for k, v in parts)
    body += f'--{b}\r\nContent-Disposition: form-data; name="t"; filename="t.xml"\r\nContent-Type: text/xml\r\n\r\n{vot}\r\n--{b}--\r\n'
    req = urllib.request.Request(url, data=body.encode(), headers={**UA, "Content-Type": f"multipart/form-data; boundary={b}"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read().decode("utf-8", "replace")


def by_epic(txt):
    out = {}
    for row in csv.DictReader(io.StringIO(txt)):
        out.setdefault(str(row.get("epic", "")).strip(), []).append(row)
    for v in out.values():
        v.sort(key=lambda x: float(x.get("d") or 99))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("inp"); ap.add_argument("--out", default="xmatch"); ap.add_argument("--threads", type=int, default=8)
    a = ap.parse_args()
    os.makedirs(f"{a.out}/raw", exist_ok=True)
    rows = list(csv.DictReader(open(a.inp), delimiter="\t"))
    vot = votable(rows)
    res = {}

    t = time.time()
    q = ("SELECT t.epic, b.main_id, b.otype, DISTANCE(POINT('ICRS', b.ra, b.dec), POINT('ICRS', t.ra, t.dec))*3600 AS d "
         "FROM basic AS b JOIN TAP_UPLOAD.t AS t ON 1=CONTAINS(POINT('ICRS', b.ra, b.dec), CIRCLE('ICRS', t.ra, t.dec, 5/3600.))")
    for base in ("https://simbad.cfa.harvard.edu", "https://simbad.cds.unistra.fr", "https://simbad.u-strasbg.fr"):
        try:
            txt = tap_upload(base + "/simbad/sim-tap/sync", q, vot); open(f"{a.out}/raw/simbad.csv", "w").write(txt)
            res["simbad"] = by_epic(txt); print("SIMBAD ok via", base, len(res["simbad"]), "stars matched", round(time.time() - t), "s", flush=True)
            break
        except Exception as ex:  # noqa: BLE001
            print("SIMBAD failed via", base, str(ex)[:200], flush=True)

    t = time.time()
    q = ("SELECT t.epic, g.source_id, g.phot_g_mean_mag, g.ruwe, "
         "DISTANCE(POINT('ICRS', g.ra, g.dec), POINT('ICRS', t.ra, t.dec))*3600 AS d, v.best_class_name, e.frequency "
         "FROM gaiadr3.gaia_source AS g JOIN tap_upload.t AS t ON 1=CONTAINS(POINT('ICRS', g.ra, g.dec), CIRCLE('ICRS', t.ra, t.dec, 12/3600.)) "
         "LEFT OUTER JOIN gaiadr3.vari_classifier_result AS v ON v.source_id = g.source_id "
         "LEFT OUTER JOIN gaiadr3.vari_eclipsing_binary AS e ON e.source_id = g.source_id")
    try:
        txt = tap_upload("https://gea.esac.esa.int/tap-server/tap/sync", q, vot); open(f"{a.out}/raw/gaia.csv", "w").write(txt)
        res["gaia"] = by_epic(txt); print("Gaia ok", len(res["gaia"]), "stars matched", round(time.time() - t), "s", flush=True)
    except Exception as ex:  # noqa: BLE001
        print("Gaia failed", str(ex)[:300], flush=True)

    def vsx(r):
        u = "https://www.aavso.org/vsx/index.php?" + urllib.parse.urlencode(
            {"view": "api.list", "ra": r["ra"], "dec": r["dec"], "radius": 10 / 3600, "format": "json"})
        try:
            j = json.loads(get(u, timeout=25, tries=2))
            objs = (j.get("VSXObjects") or {}).get("VSXObject") or []
            if isinstance(objs, dict):
                objs = [objs]
            return [(o.get("Name", ""), o.get("VariabilityType", ""), o.get("Period", "")) for o in objs]
        except Exception as ex:  # noqa: BLE001
            return f"err {str(ex)[:80]}"
    t = time.time()
    with ThreadPoolExecutor(a.threads) as ex:
        vs = dict(zip([r["epic"] for r in rows], ex.map(vsx, rows)))
    nerr = sum(isinstance(v, str) for v in vs.values())
    print("VSX done", len(vs) - nerr, "ok,", nerr, "errors,", round(time.time() - t), "s", flush=True)
    json.dump(vs, open(f"{a.out}/raw/vsx.json", "w"))

    tois = load_tois(); print("TOI list", None if tois is None else len(tois), flush=True)
    try:
        pls = load_planets(); print("confirmed planets", len(pls), flush=True)
    except Exception as ex:  # noqa: BLE001
        pls = None; print("planet list failed", ex, flush=True)

    cols = ["epic", "P", "depth", "known_planet", "toi", "simbad", "simbad_type", "vsx", "vsx_type", "vsx_period",
            "gaia_G", "gaia_ruwe", "gaia_nb12", "gaia_nb_dG", "gaia_var", "gaia_eb_P"]
    wf = open(f"{a.out}/xmatch.tsv", "w"); w = csv.writer(wf, delimiter="\t"); w.writerow(cols)
    for r in rows:
        e, ra, dec = r["epic"], float(r["ra"]), float(r["dec"])
        o = {"epic": e, "P": r.get("P", ""), "depth": r.get("depth", "")}
        if tois is not None:
            o["toi"] = ";".join(f"TOI-{x[2]} {x[3]} P={x[4]}" for s_, x in sorted((sep(ra, dec, x[0], x[1]), x) for x in tois if abs(x[1] - dec) < 0.01) if s_ < 21) or "-"
        if pls is not None:
            o["known_planet"] = ";".join(f"{p[2]} P={p[3]}" for s_, p in sorted((sep(ra, dec, p[0], p[1]), p) for p in pls if abs(p[1] - dec) < 0.01) if s_ < 10) or "-"
        if "simbad" in res:
            m = res["simbad"].get(e, []); o["simbad"], o["simbad_type"] = (m[0]["main_id"], m[0]["otype"]) if m else ("-", "")
        else:
            o["simbad"] = "err"
        v = vs.get(e)
        if isinstance(v, list):
            o["vsx"], o["vsx_type"], o["vsx_period"] = v[0] if v else ("-", "", "")
        else:
            o["vsx"] = "err"
        if "gaia" in res:
            m = [x for x in res["gaia"].get(e, []) if x.get("phot_g_mean_mag")]
            if m:
                g0 = float(m[0]["phot_g_mean_mag"]); o["gaia_G"], o["gaia_ruwe"] = f"{g0:.2f}", m[0].get("ruwe", "")
                o["gaia_nb12"] = str(len(m) - 1)
                o["gaia_nb_dG"] = ",".join(f"{float(x['phot_g_mean_mag']) - g0:.1f}@{float(x['d']):.1f}" for x in m[1:6])
                o["gaia_var"] = m[0].get("best_class_name") or "-"
                fr = m[0].get("frequency")
                o["gaia_eb_P"] = f"{1 / float(fr):.5f}" if fr else "-"
            else:
                o["gaia_G"] = "-"
        else:
            o["gaia_G"] = "err"
        w.writerow([o.get(c, "") for c in cols]); wf.flush()
    print("wrote", len(rows), "rows", flush=True)


if __name__ == "__main__":
    main()
