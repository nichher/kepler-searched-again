#!/usr/bin/env python3
"""Cross-match K2 signals of interest with public catalogs (run where the network is open, e.g. GitHub Actions).

Input: TSV with columns epic, ra, dec, P (days), depth (ppm). Output (to --out dir):
  xmatch.tsv   one row per star: SIMBAD name/type, VSX type/period, Gaia DR3 (G, RUWE, neighbours within 12"
               and how much fainter, variability class, eclipsing-binary period), EPIC (Kp, Teff, radius), nearest
               TOI, and the VizieR catalogs (titles) that list a source within 4" of the star.
  raw/<epic>.txt the raw answers, for checking.
Every query is a free public service; failures are recorded as "err" and the rest go on.
"""
import argparse, csv, io, json, math, os, sys, time, urllib.parse, urllib.request

UA = {"User-Agent": "k2-xmatch/1.0 (research script)"}


def get(url, data=None, timeout=60, tries=3):
    for k in range(tries):
        try:
            req = urllib.request.Request(url, data=data, headers=UA)
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read().decode("utf-8", "replace")
        except Exception as e:  # noqa: BLE001
            err = e
            time.sleep(2 + 3 * k)
    raise err


def vizier(source, ra, dec, rad_s, cols="**", maxrows=50):
    q = {"-source": source, "-c": f"{ra} {dec}", "-c.rs": str(rad_s), "-out": cols, "-out.add": "_r",
         "-out.max": str(maxrows), "-sort": "_r"}
    txt = get("https://vizier.cds.unistra.fr/viz-bin/asu-tsv?" + urllib.parse.urlencode(q))
    lines = [l for l in txt.splitlines() if l and not l.startswith("#")]
    if len(lines) < 3:
        return [], txt
    hdr = lines[0].split("\t")
    rows = [dict(zip(hdr, [x.strip() for x in l.split("\t")])) for l in lines[3:]]
    return rows, txt


def vizier_all(ra, dec, rad_s):
    """Titles of every VizieR table with a source within rad_s arcsec."""
    q = {"-c": f"{ra} {dec}", "-c.rs": str(rad_s), "-out.max": "1", "-out": "_r"}
    txt = get("https://vizier.cds.unistra.fr/viz-bin/asu-tsv?" + urllib.parse.urlencode(q), timeout=120)
    names, titles = [], []
    for l in txt.splitlines():
        if l.startswith("#Table"):
            names.append(l.split("\t")[1].strip() if "\t" in l else l[7:].strip())
        elif l.startswith("#Title") and len(titles) < len(names):
            titles.append(l.split("\t", 1)[-1].strip())
    return [f"{n} {t}" for n, t in zip(names, titles)], txt


def simbad(ra, dec, rad_s):
    adql = ("SELECT TOP 5 main_id, otype, sp_type, DISTANCE(POINT('ICRS',ra,dec), POINT('ICRS',%f,%f))*3600 AS r "
            "FROM basic WHERE CONTAINS(POINT('ICRS',ra,dec), CIRCLE('ICRS',%f,%f,%f))=1 ORDER BY r") % (
        ra, dec, ra, dec, rad_s / 3600.0)
    data = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql}).encode()
    txt = get("https://simbad.cds.unistra.fr/simbad/sim-tap/sync", data=data)
    return list(csv.DictReader(io.StringIO(txt))), txt


def load_tois():
    try:
        txt = get("https://exofop.ipac.caltech.edu/tess/download_toi.php?sort=toi&output=csv", timeout=180)
        rows = list(csv.DictReader(io.StringIO(txt)))
        out = []
        for r in rows:
            try:
                out.append((float(r["RA (deg)"]) if "RA (deg)" in r else hms(r["RA"], 15),
                            float(r["Dec (deg)"]) if "Dec (deg)" in r else hms(r["Dec"], 1),
                            r.get("TOI", ""), r.get("TFOPWG Disposition", ""), r.get("Period (days)", "")))
            except Exception:  # noqa: BLE001
                pass
        return out
    except Exception as e:  # noqa: BLE001
        print("TOI list failed:", e, file=sys.stderr)
        return None


def hms(s, mult):
    s = s.strip(); sign = -1 if s.startswith("-") else 1
    p = [float(x) for x in s.lstrip("+-").split(":")]
    return sign * mult * (p[0] + p[1] / 60 + p[2] / 3600)


def sep(ra1, dec1, ra2, dec2):
    d = math.radians
    c = math.sin(d(dec1)) * math.sin(d(dec2)) + math.cos(d(dec1)) * math.cos(d(dec2)) * math.cos(d(ra1 - ra2))
    return math.degrees(math.acos(max(-1, min(1, c)))) * 3600


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("inp"); ap.add_argument("--out", default="xmatch")
    a = ap.parse_args()
    os.makedirs(f"{a.out}/raw", exist_ok=True)
    tois = load_tois()
    rows = list(csv.DictReader(open(a.inp), delimiter="\t"))
    cols = ["epic", "P", "depth", "simbad", "simbad_type", "vsx", "vsx_type", "vsx_period", "gaia_G", "gaia_ruwe",
            "gaia_nb12", "gaia_nb_dG", "gaia_var", "gaia_eb_P", "epic_Kp", "epic_teff", "epic_rad", "toi",
            "n_catalogs", "flag_catalogs"]
    w = csv.writer(open(f"{a.out}/xmatch.tsv", "w"), delimiter="\t"); w.writerow(cols)
    for r in rows:
        ra, dec, e = float(r["ra"]), float(r["dec"]), r["epic"]
        o = dict.fromkeys(cols, ""); o.update(epic=e, P=r.get("P", ""), depth=r.get("depth", ""))
        raw = io.StringIO()

        def step(name, fn):
            try:
                fn()
            except Exception as ex:  # noqa: BLE001
                raw.write(f"## {name} ERROR {ex}\n"); o[name] = o[name] or "err"

        def s_simbad():
            res, txt = simbad(ra, dec, 5); raw.write("## simbad\n" + txt + "\n")
            if res: o["simbad"], o["simbad_type"] = res[0]["main_id"], res[0]["otype"]
        def s_vsx():
            res, txt = vizier("B/vsx/vsx", ra, dec, 10, "Name,Type,Period"); raw.write("## vsx\n" + txt + "\n")
            if res: o["vsx"], o["vsx_type"], o["vsx_period"] = res[0].get("Name", ""), res[0].get("Type", ""), res[0].get("Period", "")
        def s_gaia():
            res, txt = vizier("I/355/gaiadr3", ra, dec, 12, "Source,Gmag,RUWE,VarFlag"); raw.write("## gaia\n" + txt + "\n")
            res = [x for x in res if x.get("Gmag")]
            if res:
                g0 = float(res[0]["Gmag"]); o["gaia_G"], o["gaia_ruwe"] = res[0]["Gmag"], res[0].get("RUWE", "")
                o["gaia_nb12"] = str(len(res) - 1)
                o["gaia_nb_dG"] = ",".join(f"{float(x['Gmag']) - g0:.1f}@{float(x['_r']):.1f}" for x in res[1:6])
        def s_gvar():
            res, txt = vizier("I/358/vclassre", ra, dec, 3, "Source,Class,ClassSc"); raw.write("## gaia var\n" + txt + "\n")
            if res: o["gaia_var"] = res[0].get("Class", "")
            res, txt = vizier("I/358/veb", ra, dec, 3, "Source,Freq"); raw.write("## gaia eb\n" + txt + "\n")
            if res and res[0].get("Freq"):
                o["gaia_eb_P"] = f"{1 / float(res[0]['Freq']):.5f}"
        def s_epic():
            res, txt = vizier("IV/34/epic", ra, dec, 3, "ID,Kpmag,Teff,R"); raw.write("## epic\n" + txt + "\n")
            if res: o["epic_Kp"], o["epic_teff"], o["epic_rad"] = res[0].get("Kpmag", ""), res[0].get("Teff", ""), res[0].get("R", "")
        def s_all():
            names, txt = vizier_all(ra, dec, 4); raw.write("## all catalogs\n" + "\n".join(names) + "\n")
            o["n_catalogs"] = str(len(names))
            keys = ("eclips", "binar", "variab", "planet", "candidate", "transit", "flare", "rotation")
            o["flag_catalogs"] = " | ".join(n for n in names if any(k in n.lower() for k in keys))[:900]
        for name, fn in (("simbad", s_simbad), ("vsx", s_vsx), ("gaia_G", s_gaia), ("gaia_var", s_gvar),
                         ("epic_Kp", s_epic), ("n_catalogs", s_all)):
            step(name, fn); time.sleep(0.3)
        if tois is not None:
            near = [(sep(ra, dec, t[0], t[1]), t) for t in tois if abs(t[1] - dec) < 0.01]
            near = [x for x in near if x[0] < 21]
            o["toi"] = ";".join(f"TOI-{t[2]} {t[3]} P={t[4]} ({s:.0f}\")" for s, t in sorted(near)) or "-"
        else:
            o["toi"] = "err"
        w.writerow([o[c] for c in cols])
        open(f"{a.out}/raw/{e}.txt", "w").write(raw.getvalue())
        print(e, o["simbad_type"], o["vsx_type"], o["gaia_var"], o["toi"], o["n_catalogs"], flush=True)


if __name__ == "__main__":
    main()
