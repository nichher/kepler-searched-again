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


VIZ = ["https://vizier.cfa.harvard.edu", "https://vizier.nao.ac.jp", "https://vizier.cds.unistra.fr"]
SIMB = ["https://simbad.cfa.harvard.edu", "https://simbad.cds.unistra.fr"]


def get_any(bases, path, data=None, timeout=30):
    """Try each mirror in turn; remember the first one that answers."""
    err = None
    for b in list(bases):
        try:
            txt = get(b + path, data=data, timeout=timeout, tries=1)
            if bases[0] != b:
                bases.remove(b); bases.insert(0, b)
            return txt
        except Exception as e:  # noqa: BLE001
            err = e
    raise err


def vizier(source, ra, dec, rad_s, cols="**", maxrows=50):
    q = {"-source": source, "-c": f"{ra} {dec}", "-c.rs": str(rad_s), "-out": cols, "-out.add": "_r",
         "-out.max": str(maxrows), "-sort": "_r"}
    txt = get_any(VIZ, "/viz-bin/asu-tsv?" + urllib.parse.urlencode(q))
    lines = [l for l in txt.splitlines() if l and not l.startswith("#")]
    if len(lines) < 3:
        return [], txt
    hdr = lines[0].split("\t")
    rows = [dict(zip(hdr, [x.strip() for x in l.split("\t")])) for l in lines[3:]]
    return rows, txt


def vizier_all(ra, dec, rad_s):
    """Titles of every VizieR table with a source within rad_s arcsec."""
    q = {"-c": f"{ra} {dec}", "-c.rs": str(rad_s), "-out.max": "1", "-out": "_r"}
    txt = get_any(VIZ, "/viz-bin/asu-tsv?" + urllib.parse.urlencode(q), timeout=60)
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
    txt = get_any(SIMB, "/simbad/sim-tap/sync", data=data)
    return list(csv.DictReader(io.StringIO(txt))), txt


def cds_xmatch(inp_csv, cat, dist):
    """One CDS XMatch call for all stars (cat = vizier:<table> or simbad). Returns rows keyed by epic."""
    import subprocess
    for host in ("https://cdsxmatch.cds.unistra.fr", "https://cdsxmatch.u-strasbg.fr"):
        r = subprocess.run(["curl", "-sS", "--connect-timeout", "20", "--max-time", "150", "-X", "POST",
                            host + "/xmatch/api/v1/sync",
                            "-F", "request=xmatch", "-F", f"distMaxArcsec={dist}", "-F", "RESPONSEFORMAT=csv",
                            "-F", f"cat1=@{inp_csv}", "-F", "colRA1=ra", "-F", "colDec1=dec", "-F", f"cat2={cat}"],
                           capture_output=True, text=True)
        if r.returncode == 0 and "angDist" in r.stdout[:2000]:
            break
    if not (r.returncode == 0 and "angDist" in r.stdout[:2000]):
        raise RuntimeError((r.stderr or r.stdout)[:300])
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


def load_planets():
    q = "select pl_name,ra,dec,pl_orbper,disc_facility from pscomppars"
    txt = get("https://exoplanetarchive.ipac.caltech.edu/TAP/sync?" + urllib.parse.urlencode({"query": q, "format": "csv"}),
              timeout=120)
    out = []
    for r in csv.DictReader(io.StringIO(txt)):
        try:
            out.append((float(r["ra"]), float(r["dec"]), r["pl_name"], r["pl_orbper"], r["disc_facility"]))
        except ValueError:
            pass
    return out


def one_star(r, a):
    ra, dec, e = float(r["ra"]), float(r["dec"]), r["epic"]
    o = {"epic": e, "P": r.get("P", ""), "depth": r.get("depth", "")}
    raw = io.StringIO()

    def step(name, fn):
        try:
            fn()
        except Exception as ex:  # noqa: BLE001
            raw.write(f"## {name} ERROR {ex}\n"); o[name] = "err"

    def s_simbad():
        res, txt = simbad(ra, dec, 5); raw.write("## simbad\n" + txt + "\n")
        o["simbad"], o["simbad_type"] = (res[0]["main_id"], res[0]["otype"]) if res else ("-", "")
    def s_vsx():
        res, txt = vizier("B/vsx/vsx", ra, dec, 10, "Name,Type,Period"); raw.write("## vsx\n" + txt + "\n")
        o["vsx"], o["vsx_type"], o["vsx_period"] = (res[0].get("Name", ""), res[0].get("Type", ""), res[0].get("Period", "")) if res else ("-", "", "")
    def s_gaia():
        res, txt = vizier("I/355/gaiadr3", ra, dec, 12, "Source,Gmag,RUWE"); raw.write("## gaia\n" + txt + "\n")
        res = [x for x in res if x.get("Gmag")]
        if res:
            g0 = float(res[0]["Gmag"]); o["gaia_G"], o["gaia_ruwe"] = res[0]["Gmag"], res[0].get("RUWE", "")
            o["gaia_nb12"] = str(len(res) - 1)
            o["gaia_nb_dG"] = ",".join(f"{float(x['Gmag']) - g0:.1f}@{float(x['_r']):.1f}" for x in res[1:6])
        else:
            o["gaia_G"] = "-"
    def s_gvar():
        res, txt = vizier("I/358/vclassre", ra, dec, 3, "Source,Class"); raw.write("## gaia var\n" + txt + "\n")
        o["gaia_var"] = res[0].get("Class", "") if res else "-"
        res, txt = vizier("I/358/veb", ra, dec, 3, "Source,Freq"); raw.write("## gaia eb\n" + txt + "\n")
        o["gaia_eb_P"] = (f"{1 / float(res[0]['Freq']):.5f}" if res[0].get("Freq") else "yes") if res else "-"
    B = getattr(a, "bulk", {})
    def f(x):
        try: return float(x)
        except Exception: return None  # noqa: E701
    if "simbad" in B:
        m = B["simbad"].get(e, []); o["simbad"] = pick(m[0], "main_id") if m else "-"
        o["simbad_type"] = pick(m[0], "main_type", "otype", "other_types") if m else ""
    if "vsx" in B:
        m = B["vsx"].get(e, [])
        o["vsx"], o["vsx_type"], o["vsx_period"] = (pick(m[0], "Name"), pick(m[0], "Type"), pick(m[0], "Period")) if m else ("-", "", "")
    if "gaia" in B:
        m = [x for x in B["gaia"].get(e, []) if f(pick(x, "Gmag")) is not None]
        if m:
            g0 = f(pick(m[0], "Gmag")); o["gaia_G"], o["gaia_ruwe"] = pick(m[0], "Gmag"), pick(m[0], "RUWE")
            o["gaia_nb12"] = str(len(m) - 1)
            o["gaia_nb_dG"] = ",".join(f"{f(pick(x, 'Gmag')) - g0:.1f}@{f(x['angDist']):.1f}" for x in m[1:6])
        else:
            o["gaia_G"] = "-"
    if "gvar" in B:
        m = B["gvar"].get(e, []); o["gaia_var"] = pick(m[0], "Class") if m else "-"
    if "geb" in B:
        m = B["geb"].get(e, []); fr = f(pick(m[0], "Freq")) if m else None
        o["gaia_eb_P"] = (f"{1 / fr:.5f}" if fr else "yes") if m else "-"
    need = {"simbad": "simbad", "vsx": "vsx", "gaia_G": "gaia", "gaia_var": "gvar"}
    for name, fn in (("simbad", s_simbad), ("vsx", s_vsx), ("gaia_G", s_gaia), ("gaia_var", s_gvar)):
        if need[name] not in B or (name == "gaia_var" and "geb" not in B):
            step(name, fn)
    if a._i < a.all_limit:
        try:
            names, txt = vizier_all(ra, dec, 4)
            o["n_catalogs"] = str(len(names))
            keys = ("eclips", "binar", "variab", "planet", "candidate", "transit", "flare", "rotation")
            o["flag_catalogs"] = " | ".join(n for n in names if any(k in n.lower() for k in keys))[:900]
            raw.write("## all catalogs\n" + "\n".join(names) + "\n")
        except Exception:  # noqa: BLE001
            o["n_catalogs"] = "err"
    open(f"{a.out}/raw/{e}.txt", "w").write(raw.getvalue())
    return o


def main():
    from concurrent.futures import ThreadPoolExecutor
    ap = argparse.ArgumentParser()
    ap.add_argument("inp"); ap.add_argument("--out", default="xmatch")
    ap.add_argument("--all-limit", type=int, default=0, help="also list every VizieR catalog near the first N stars (slow)")
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args()
    os.makedirs(f"{a.out}/raw", exist_ok=True)
    t1 = time.time(); tois = load_tois(); print("TOI list", None if tois is None else len(tois), "in", round(time.time() - t1), "s", flush=True)
    try:
        pls = load_planets(); print("confirmed planets", len(pls), flush=True)
    except Exception as ex:  # noqa: BLE001
        pls = None; print("planet list failed", ex, flush=True)
    rows = list(csv.DictReader(open(a.inp), delimiter="\t"))
    for host_list, path in ((VIZ, "/viz-bin/asu-tsv?-source=B/vsx/vsx&-c=0+0&-c.rs=1"), (SIMB, "/simbad/sim-tap/availability")):
        for b in list(host_list):
            t = time.time()
            try:
                get(b + path, timeout=20, tries=1); print("reachable", b, round(time.time() - t, 1), "s", flush=True)
            except Exception as ex:  # noqa: BLE001
                print("NOT reachable", b, ex, flush=True); host_list.remove(b); host_list.append(b)
    bulk = {}
    tmp = f"{a.out}/in.csv"
    with open(tmp, "w") as f:
        f.write("epic,ra,dec\n" + "".join(f"{r['epic']},{r['ra']},{r['dec']}\n" for r in rows))
    for name, cat, dist in (("simbad", "simbad", 5), ("vsx", "vizier:B/vsx/vsx", 10), ("gaia", "vizier:I/355/gaiadr3", 12),
                            ("gvar", "vizier:I/358/vclassre", 3), ("geb", "vizier:I/358/veb", 3)):
        t = time.time()
        try:
            res, txt = cds_xmatch(tmp, cat, dist); bulk[name] = res
            open(f"{a.out}/raw/bulk_{name}.csv", "w").write(txt)
            print("bulk", name, "ok", len(res), "stars matched in", round(time.time() - t), "s", flush=True)
        except Exception as ex:  # noqa: BLE001
            print("bulk", name, "FAILED", str(ex)[:200], flush=True)
    a.bulk = bulk
    cols = ["epic", "P", "depth", "known_planet", "toi", "simbad", "simbad_type", "vsx", "vsx_type", "vsx_period",
            "gaia_G", "gaia_ruwe", "gaia_nb12", "gaia_nb_dG", "gaia_var", "gaia_eb_P", "n_catalogs", "flag_catalogs"]
    jobs = []
    with ThreadPoolExecutor(a.threads) as ex:
        for i, r in enumerate(rows):
            a2 = argparse.Namespace(**vars(a)); a2._i = i
            jobs.append((r, ex.submit(one_star, r, a2)))
        wf = open(f"{a.out}/xmatch.tsv", "w"); w = csv.writer(wf, delimiter="\t"); w.writerow(cols)
        t0 = time.time()
        for r, f in jobs:
            o = f.result(); ra, dec = float(r["ra"]), float(r["dec"])
            if tois is not None:
                near = sorted((sep(ra, dec, t[0], t[1]), t) for t in tois if abs(t[1] - dec) < 0.01)
                o["toi"] = ";".join(f"TOI-{t[2]} {t[3]} P={t[4]}" for s_, t in near if s_ < 21) or "-"
            else:
                o["toi"] = "err"
            if pls is not None:
                near = sorted((sep(ra, dec, p[0], p[1]), p) for p in pls if abs(p[1] - dec) < 0.01)
                o["known_planet"] = ";".join(f"{p[2]} P={p[3]} ({p[4]})" for s_, p in near if s_ < 10) or "-"
            else:
                o["known_planet"] = "err"
            w.writerow([o.get(c, "") for c in cols]); wf.flush()
            print(o["epic"], o.get("known_planet"), o.get("toi"), o.get("simbad_type"), o.get("vsx_type"), o.get("gaia_var"),
                  o.get("gaia_eb_P"), f"{time.time() - t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()
