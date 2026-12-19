#!/usr/bin/env python3
"""DR4 gaia_source cones (radius R arcsec) around KOI hosts, 40 cones OR'ed per query.
Resumable per batch. kepid is assigned locally (every host within R of a source gets a row).
Usage: python3 -I cones.py koi_hosts.csv OUTDIR [R]"""
import csv, io, math, os, sys, time, urllib.parse, urllib.request

TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
COLS = ("source_id,ra,dec,phot_g_mean_mag,bp_rp,parallax,parallax_error,pmra,pmra_error,pmdec,pmdec_error,ruwe,"
        "astrometric_excess_noise,astrometric_params,ipd_frac_multi_peak,ipd_gof_harmonic_amplitude,ipd_frac_odd_win,"
        "radial_velocity,radial_velocity_error,rv_nb_transits,rv_renormalised_gof,rv_expected_sig_to_noise,"
        "fraction_double_lined,rv_assumed_sb2,rv_single_outlier_probability,vbroad,teff,logg,mh,distance_gspphot,"
        "blended,unreliable_astrometry,phot_variable_flag,visibility_periods_used")
NB = 40


def run(q):
    d = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}).encode()
    for i in range(5):
        try:
            with urllib.request.urlopen(urllib.request.Request(TAP, data=d), timeout=120) as f:
                t = f.read().decode()
            if t.lstrip().startswith("<"):
                raise RuntimeError(t[:200])
            return t
        except Exception as e:
            print("  retry", i, type(e).__name__, str(e)[:120], flush=True)
            time.sleep(5 * (i + 1) ** 2)
    return None


if __name__ == "__main__":
    rows = list(csv.DictReader(open(sys.argv[1])))
    od = sys.argv[2]; R = float(sys.argv[3]) if len(sys.argv) > 3 else 20.0
    os.makedirs(od, exist_ok=True)
    for lo in range(0, len(rows), NB):
        out = os.path.join(od, f"b{lo:05d}.csv")
        if os.path.exists(out):
            continue
        ch = rows[lo:lo + NB]
        w = " OR ".join(f"1=CONTAINS(POINT(ra,dec),CIRCLE({r['ra']},{r['dec']},{R/3600.0}))" for r in ch)
        t = run(f"SELECT {COLS} FROM gaiadr4.gaia_source WHERE {w}")
        if t is None:
            print(lo, "FAILED", flush=True); continue
        src = list(csv.DictReader(io.StringIO(t)))
        res = []
        for s in src:
            ra, de = float(s["ra"]), float(s["dec"])
            for r in ch:
                sep = math.hypot((ra - float(r["ra"])) * math.cos(math.radians(de)), de - float(r["dec"])) * 3600
                if sep <= R + 0.01:
                    res.append(dict(kepid=r["kepid"], kepmag=r["kepmag"], sep=round(sep, 4), **s))
        with open(out + ".tmp", "w") as f:
            if res:
                wr = csv.DictWriter(f, fieldnames=list(res[0].keys())); wr.writeheader(); wr.writerows(res)
        os.replace(out + ".tmp", out)
        print(lo, len(res), "rows", flush=True)
