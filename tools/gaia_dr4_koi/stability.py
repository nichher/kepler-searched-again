#!/usr/bin/env python3
"""Holman & Wiegert (1999) stability check of KOIs vs DR4 inner-binary orbits. Usage: python3 -I stability.py DATADIR"""
import csv, os, sys
D = sys.argv[1]
mass = {}
for r in csv.DictReader(open(os.path.join(D, "nss_masses_hosts.csv"))):
    mass.setdefault(r["source_id"], []).append(r)
def f(x):
    try: return float(x)
    except: return None
rows = []
for x in csv.DictReader(open(os.path.join(D, "match_nss_two_body_orbit.csv"))):
    Pb, e = f(x["period"]), f(x["eccentricity"]) or 0.0
    if Pb is None: continue
    m1 = m2 = None
    for m in mass.get(x["source_id"], []):
        m1 = m1 or f(m["m1"]); m2 = m2 or f(m["m2"]) or f(m["m2_lower"])
    m1 = m1 or 1.0; m2 = m2 or 0.3
    mu = m2 / (m1 + m2)
    aS = 0.464 - 0.380*mu - 0.631*e + 0.586*mu*e + 0.150*e*e - 0.198*mu*e*e   # around primary, in units of a_b
    aP = 1.60 + 5.10*e - 2.22*e*e + 4.12*mu - 4.27*e*mu - 5.09*mu*mu + 4.61*e*e*mu*mu
    # periods: S-type around primary uses M1, P-type uses M1+M2
    PS = Pb * aS**1.5 * ((m1 + m2) / m1) ** 0.5 if aS > 0 else 0
    PP = Pb * aP**1.5
    for k in x["kois"].split(";"):
        n, d, p, nm = k.split(":", 3); p = float(p)
        if d == "FALSE POSITIVE": continue
        if abs(p / Pb - 1) < 0.02: verdict = "P_match(EB)"
        elif PS < p < PP: verdict = "FORBIDDEN"
        else: verdict = "ok_S" if p <= PS else "ok_P"
        rows.append(dict(kepid=x["kepid"], koi=n, disp=d, name=nm, P_koi=p, sol=x["solution_type"], sig=x["significance"][:6],
                         P_bin=round(Pb, 2), P_err=x["period_error"][:6], e=round(e, 2), m1=round(m1, 2), m2=round(m2, 3),
                         P_S_max=round(PS, 2), P_P_min=round(PP, 1), verdict=verdict))
with open(os.path.join(D, "stability.csv"), "w") as fo:
    w = csv.DictWriter(fo, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
for r in rows:
    if r["verdict"] != "ok_S" and r["verdict"] != "ok_P":
        print(r)
