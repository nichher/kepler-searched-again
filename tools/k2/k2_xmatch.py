#!/usr/bin/env python3
"""Cross-match K2 signals of interest with public catalogs (run where the network is open, e.g. GitHub Actions).
One CDS XMatch call per catalog for all stars; the optional all-catalog VizieR cone (--all-limit) is per star and slow.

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
    txt = get("https://vizier.cds.unistra.fr/viz-bin/asu-tsv?" + urllib.parse.urlencode(q), timeout=60, tries=1)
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


def cds_xmatch(inp_csv, cat, dist):
    """One CDS XMatch call for all stars (cat = vizier:<table> or simbad). Returns rows keyed by epic."""
    import subprocess
    r = subprocess.run(["curl", "-sS", "--max-time", "150", "-X", "POST",
                        "https://cdsxmatch.u-strasbg.fr/xmatch/api/v1/sync",
                        "-F", "request=xmatch", "-F", f"distMaxArcsec={dist}", "-F", "RESPONSEFORMAT=csv",
                        "-F", f"cat1=@{inp_csv}", "-F", "colRA1=ra", "-F", "colDec1=dec", "-F", f"cat2={cat}"],
                       capture_output=True, text=True)
    out = {}
    for row in csv.DictReader(io.StringIO(r.stdout)):
        out.setdefault(row.get("epic", ""), []).append(row)
    for v in out.values():
        v.sort(key=lambda x: float(x.get("angDist") or 99))
    return out, r.stdout[:20000] + r.stderr


def pick(row, *names):
    for n in names:
        for k in row:
            if k == n or k.lower() == n.lower():
                return row[k]
    return ""


def load_tois():
    try:
        txt = get("https://exofop.ipac.caltech.edu/tess/download_toi.php?sort=toi&output=csv", timeout=90, tries=2)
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
    ap.add_argument("--all-limit", type=int, default=0, help="also list every VizieR catalog near the first N stars (slow)")
    a = ap.parse_args()
    os.makedirs(f"{a.out}/raw", exist_ok=True)
    t1 = time.time(); tois = load_tois(); print("TOI list", None if tois is None else len(tois), "in", round(time.time() - t1), "s", flush=True)
    rows = list(csv.DictReader(open(a.inp), delimiter="\t"))
    cols = ["epic", "P", "depth", "simbad", "simbad_type", "vsx", "vsx_type", "vsx_period", "gaia_G", "gaia_ruwe",
            "gaia_nb12", "gaia_nb_dG", "gaia_var", "gaia_eb_P", "epic_Kp", "epic_teff", "epic_rad", "toi",
            "n_catalogs", "flag_catalogs"]
    w = csv.writer(open(f"{a.out}/xmatch.tsv", "w"), delimiter="\t"); w.writerow(cols)
    import tempfile
    tmp = tempfile.NamedTemporaryFile("w", suffix=".csv", delete=False)
    tmp.write("epic,ra,dec\n" + "".join(f"{r['epic']},{r['ra']},{r['dec']}\n" for r in rows)); tmp.close()
    X = {}; t0 = time.time()
    for key, cat, dist in (("simbad", "simbad", 5), ("vsx", "vizier:B/vsx/vsx", 10), ("gaia", "vizier:I/355/gaiadr3", 12),
                           ("gvar", "vizier:I/358/vclassre", 3), ("geb", "vizier:I/358/veb", 3), ("epic", "vizier:IV/34/epic", 3)):
        try:
            X[key], txt = cds_xmatch(tmp.name, cat, dist)
        except Exception as ex:  # noqa: BLE001
            X[key], txt = None, f"ERROR {ex}"
        open(f"{a.out}/raw/_{key}.csv", "w").write(txt)
        print(key, "matched", None if X[key] is None else len(X[key]), "after", round(time.time() - t0), "s", flush=True)
    for i, r in enumerate(rows):
        ra, dec, e = float(r["ra"]), float(r["dec"]), r["epic"]
        o = dict.fromkeys(cols, ""); o.update(epic=e, P=r.get("P", ""), depth=r.get("depth", ""))
        def first(key):
            if X[key] is None:
                return None
            return X[key].get(e, [])
        v = first("simbad")
        if v is None: o["simbad"] = "err"
        elif v: o["simbad"], o["simbad_type"] = pick(v[0], "main_id"), pick(v[0], "main_type", "otype")
        v = first("vsx")
        if v is None: o["vsx"] = "err"
        elif v: o["vsx"], o["vsx_type"], o["vsx_period"] = pick(v[0], "Name"), pick(v[0], "Type"), pick(v[0], "Period")
        v = first("gaia")
        if v is None: o["gaia_G"] = "err"
        elif v:
            v = [x for x in v if pick(x, "Gmag")]
            if v:
                g0 = float(pick(v[0], "Gmag")); o["gaia_G"], o["gaia_ruwe"] = pick(v[0], "Gmag"), pick(v[0], "RUWE")
                o["gaia_nb12"] = str(len(v) - 1)
                o["gaia_nb_dG"] = ",".join(f"{float(pick(x, 'Gmag')) - g0:.1f}@{float(x['angDist']):.1f}" for x in v[1:6])
        v = first("gvar")
        if v: o["gaia_var"] = pick(v[0], "Class")
        v = first("geb")
        if v:
            f = pick(v[0], "Freq")
            o["gaia_eb_P"] = f"{1 / float(f):.5f}" if f else "yes"
        v = first("epic")
        if v: o["epic_Kp"], o["epic_teff"], o["epic_rad"] = pick(v[0], "Kpmag", "Kp"), pick(v[0], "Teff"), pick(v[0], "R", "Rad")
        if i < a.all_limit:
            try:
                names, txt = vizier_all(ra, dec, 4)
                o["n_catalogs"] = str(len(names))
                keys = ("eclips", "binar", "variab", "planet", "candidate", "transit", "flare", "rotation")
                o["flag_catalogs"] = " | ".join(n for n in names if any(k in n.lower() for k in keys))[:900]
                open(f"{a.out}/raw/{e}.txt", "w").write("\n".join(names))
            except Exception as ex:  # noqa: BLE001
                o["n_catalogs"] = "err"
        if tois is not None:
            near = [(sep(ra, dec, t[0], t[1]), t) for t in tois if abs(t[1] - dec) < 0.01]
            near = [x for x in near if x[0] < 21]
            o["toi"] = ";".join(f"TOI-{t[2]} {t[3]} P={t[4]} ({s:.0f}\")" for s, t in sorted(near)) or "-"
        else:
            o["toi"] = "err"
        w.writerow([o[c] for c in cols])
        print(e, o["simbad_type"], o["vsx_type"], o["gaia_var"], o["gaia_eb_P"], o["toi"], o["n_catalogs"], flush=True)


if __name__ == "__main__":
    main()
