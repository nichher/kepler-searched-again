#!/usr/bin/env python3
"""Positional match of Gaia DR4 box tables to KOI hosts (cumulative table coordinates).
Usage: python3 -I match_nss.py DATADIR  -> DATADIR/match_<table>.csv"""
import csv, math, os, sys

D = sys.argv[1]
R = float(sys.argv[2]) if len(sys.argv) > 2 else 3.0
koi = list(csv.DictReader(open(os.path.join(D, "koi_cum.csv"))))
hosts = {}
for k in koi:
    hosts.setdefault(k["kepid"], {"ra": float(k["ra"]), "dec": float(k["dec"]), "kois": []})["kois"].append(k)
cell = 0.01
grid = {}
for kid, h in hosts.items():
    grid.setdefault((math.floor(h["ra"] / cell), math.floor(h["dec"] / cell)), []).append(kid)


def near(ra, de):
    cx, cy = math.floor(ra / cell), math.floor(de / cell)
    best = None
    for dx in (-1, 0, 1):
        for dy in (-1, 0, 1):
            for kid in grid.get((cx + dx, cy + dy), []):
                h = hosts[kid]
                s = math.hypot((ra - h["ra"]) * math.cos(math.radians(de)), de - h["dec"]) * 3600
                if s <= R and (best is None or s < best[1]):
                    best = (kid, s)
    return best


for tab, rac, dec in [("nss_two_body_orbit", "ra", "dec"), ("nss_acceleration_astro", "ra", "dec"),
                      ("nss_multiple_orbits", "ra", "dec"), ("rvs_two_body_orbit", "ra", "dec"),
                      ("nss_masses", "ra", "dec"), ("vari_eclipsing_binary", "ra", "dec"),
                      ("nss_resolved_pair", "ra_primary", "dec_primary")]:
    p = os.path.join(D, tab + ".csv")
    if not os.path.exists(p):
        print(tab, "missing"); continue
    rows = list(csv.DictReader(open(p)))
    rows = [{k.lower(): v for k, v in r.items()} for r in rows]
    out = []
    for r in rows:
        try:
            m = near(float(r[rac]), float(r[dec]))
        except (ValueError, KeyError):
            continue
        if m:
            kid, s = m
            ks = hosts[kid]["kois"]
            r2 = {"kepid": kid, "sep": round(s, 3),
                  "kois": ";".join(f"{k['kepoi_name']}:{k['koi_disposition']}:{float(k['koi_period']):.6f}:{k['kepler_name']}" for k in ks)}
            r2.update(r)
            out.append(r2)
    with open(os.path.join(D, f"match_{tab}.csv"), "w") as f:
        if out:
            w = csv.DictWriter(f, fieldnames=list(out[0].keys())); w.writeheader(); w.writerows(out)
    print(tab, len(rows), "->", len(out), "KOI-host matches,", len({o["kepid"] for o in out}), "hosts")
