#!/usr/bin/env python3
"""Build a per-KOI-host DR4 table from the 20" cones: primary match, binarity flags, co-moving neighbours.
Usage: python3 -I hosts.py DATADIR"""
import csv, glob, math, os, sys

D = sys.argv[1]
koi = list(csv.DictReader(open(os.path.join(D, "koi_cum.csv"))))
byk = {}
for k in koi:
    byk.setdefault(k["kepid"], []).append(k)


def f(x):
    try:
        v = float(x)
        return v if math.isfinite(v) else None
    except (TypeError, ValueError):
        return None


cones = {}
for p in sorted(glob.glob(os.path.join(D, "cones", "b*.csv"))):
    for r in csv.DictReader(open(p)):
        cones.setdefault(r["kepid"], {})[r["source_id"]] = r

out, comov = [], []
for kid, srcs in cones.items():
    S = list(srcs.values())
    kp = f(S[0]["kepmag"])
    # primary: within 3", G within 2 mag of Kp, prefer small sep and small |G-Kp|
    cand = [s for s in S if f(s["sep"]) <= 3.0 and f(s["phot_g_mean_mag"]) is not None]
    if kp is not None:
        cand = [s for s in cand if abs(f(s["phot_g_mean_mag"]) - kp) < 2.0] or cand
    if not cand:
        continue
    pr = min(cand, key=lambda s: f(s["sep"]) + (abs(f(s["phot_g_mean_mag"]) - kp) if kp else 0))
    g0, plx0, e0 = f(pr["phot_g_mean_mag"]), f(pr["parallax"]), f(pr["parallax_error"])
    pmra0, pmde0 = f(pr["pmra"]), f(pr["pmdec"])
    ra0, de0 = f(pr["ra"]), f(pr["dec"])
    nb4 = []   # any source within 4" (blend risk), with dG
    ncm = 0
    for s in S:
        if s is pr:
            continue
        ds = math.hypot((f(s["ra"]) - ra0) * math.cos(math.radians(de0)), f(s["dec"]) - de0) * 3600
        gs = f(s["phot_g_mean_mag"])
        if ds < 4 and gs is not None and g0 is not None:
            nb4.append(f"{ds:.2f}\"/dG{gs-g0:+.1f}")
        plx, pe = f(s["parallax"]), f(s["parallax_error"])
        if None in (plx, pe, plx0, e0, pmra0, pmde0) or f(s["pmra"]) is None:
            continue
        if plx0 / e0 < 5 or plx / pe < 3:
            continue
        dplx = abs(plx - plx0) / math.hypot(pe, e0)
        dmu = math.hypot(f(s["pmra"]) - pmra0, f(s["pmdec"]) - pmde0)
        dmu_e = math.hypot(math.hypot(f(s["pmra_error"]) or 0, f(s["pmra_error"]) or 0),
                           math.hypot(f(s["pmdec_error"]) or 0, f(s["pmdec_error"]) or 0))
        # max orbital proper-motion difference for total mass 5 Msun at projected sep (El-Badry+2021 style)
        sep_au = ds * 1000 / plx0
        dmu_orb = 0.44 * plx0 ** 1.5 * ds ** -0.5 if ds > 0 else 99
        dv_kms = 4.74 * dmu / plx0
        if dplx < 3 and dmu < dmu_orb + 2 * dmu_e:
            ncm += 1
            comov.append(dict(kepid=kid, primary=pr["source_id"], companion=s["source_id"], sep_arcsec=round(ds, 3),
                              sep_au=round(sep_au), G1=g0, G2=gs, dG=round(gs - g0, 2) if gs and g0 else "",
                              plx1=plx0, plx2=plx, dplx_sig=round(dplx, 2), dmu=round(dmu, 3), dv_kms=round(dv_kms, 2),
                              ruwe2=s["ruwe"], bp_rp2=s["bp_rp"],
                              kois=";".join(f"{k['kepoi_name']}:{k['koi_disposition']}:{k['kepler_name']}" for k in byk.get(kid, []))))
    ks = byk.get(kid, [])
    disp = "CONF" if any(k["koi_disposition"] == "CONFIRMED" for k in ks) else (
        "CAND" if any(k["koi_disposition"] == "CANDIDATE" for k in ks) else "FP")
    row = dict(kepid=kid, disp=disp, n_koi=len(ks), source_id=pr["source_id"], sep=pr["sep"], kepmag=kp,
               G=g0, bp_rp=pr["bp_rp"], plx=plx0, plx_err=e0, ruwe=pr["ruwe"], aen=pr["astrometric_excess_noise"],
               ipd_multi=pr["ipd_frac_multi_peak"], ipd_harm=pr["ipd_gof_harmonic_amplitude"],
               rv=pr["radial_velocity"], rv_err=pr["radial_velocity_error"], rv_n=pr["rv_nb_transits"],
               rv_gof=pr["rv_renormalised_gof"], rv_sn=pr["rv_expected_sig_to_noise"],
               f_dl=pr["fraction_double_lined"], sb2=pr["rv_assumed_sb2"], vbroad=pr["vbroad"], teff=pr["teff"],
               logg=pr["logg"], blended=pr["blended"], unrel_astrom=pr["unreliable_astrometry"],
               n_within4=len(nb4), within4=" ".join(nb4), n_comoving20=ncm,
               kois=";".join(f"{k['kepoi_name']}:{k['koi_disposition']}:{float(k['koi_period']):.4f}:{k['koi_prad']}:{k['kepler_name']}" for k in ks))
    out.append(row)

for name, rows in (("hosts_dr4.csv", out), ("comoving_dr4.csv", comov)):
    with open(os.path.join(D, name), "w") as fo:
        w = csv.DictWriter(fo, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
print("hosts with cones", len(cones), "primary matched", len(out), "comoving pairs", len(comov))
