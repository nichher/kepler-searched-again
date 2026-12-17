#!/usr/bin/env python3
"""Cross-match Gaia DR4 companion / transit candidates with Kepler targets and KOIs.

Pulls, for the Kepler field box, the Gaia DR4 tables
  gaiadr4.gaia_exoplanet_candidates   (astrometric, RV and photometric candidates)
  gaiadr4.vari_planetary_transit      (Gaia photometric transit candidates)
  gaiadr4.vari_compact_companion      (ellipsoidal compact-companion candidates)
and, for the matched source_ids, gaiadr4.nss_two_body_orbit and gaiadr4.nss_masses.
Positions are matched (default 2.5 arcsec) to the Kepler DR25 stellar table and
joined with the KOI cumulative table, both from the NASA Exoplanet Archive TAP.

Output: one CSV row per (Gaia candidate, KIC match, orbit solution).
Only public catalogues are queried; no light curves are read.

Usage: python3 tools/gaia_dr4_kepler_xmatch.py OUTDIR [--radius 2.5]
"""
import argparse
import csv
import io
import math
import os
import sys
import time
import urllib.parse
import urllib.request

GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
NEA_TAP = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
BOX = (279.0, 302.5, 36.0, 53.0)  # RA min, RA max, Dec min, Dec max (deg)


def tap(url, query, fmt="csv", timeout=300, tries=3):
    """Run a synchronous ADQL query and return rows as a list of dicts.

    Column names are lower-cased (the Gaia archive returns some upper-case)."""
    data = urllib.parse.urlencode(
        {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": fmt, "QUERY": query}
    ).encode()
    last = None
    for i in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, data=data), timeout=timeout) as r:
                text = r.read().decode("utf-8", "replace")
            if text.lstrip().startswith("<"):
                raise RuntimeError("TAP returned an error document")
            rows = list(csv.DictReader(io.StringIO(text)))
            return [{k.lower(): v for k, v in row.items()} for row in rows]
        except Exception as e:  # network or TAP error: retry with backoff
            last = e
            time.sleep(5 * (i + 1))
    raise RuntimeError(f"TAP query failed after {tries} tries ({type(last).__name__})")


def box_where(ra="ra", dec="dec"):
    a, b, c, d = BOX
    return f"{ra} BETWEEN {a} AND {b} AND {dec} BETWEEN {c} AND {d}"


def fnum(x):
    try:
        v = float(x)
        return v if math.isfinite(v) else None
    except (TypeError, ValueError):
        return None


class Grid:
    """Simple 0.01-deg grid index for nearest-neighbour matching on the sky."""

    def __init__(self, rows, cell=0.01):
        self.cell = cell
        self.g = {}
        for r in rows:
            ra, de = fnum(r.get("ra")), fnum(r.get("dec"))
            if ra is None or de is None:
                continue
            self.g.setdefault((math.floor(ra / cell), math.floor(de / cell)), []).append((ra, de, r))

    def nearest(self, ra, de, radius_arcsec):
        cdec = math.cos(math.radians(de))
        # RA cells to scan must widen by 1/cos(dec)
        nra = int(math.ceil(radius_arcsec / 3600 / cdec / self.cell)) + 1
        nde = int(math.ceil(radius_arcsec / 3600 / self.cell)) + 1
        i0, j0 = math.floor(ra / self.cell), math.floor(de / self.cell)
        best = None
        for i in range(i0 - nra, i0 + nra + 1):
            for j in range(j0 - nde, j0 + nde + 1):
                for r_ra, r_de, row in self.g.get((i, j), ()):
                    sep = math.hypot((r_ra - ra) * cdec, r_de - de) * 3600
                    if sep <= radius_arcsec and (best is None or sep < best[0]):
                        best = (sep, row)
        return best


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("outdir")
    ap.add_argument("--radius", type=float, default=2.5, help="match radius, arcsec")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    kic = tap(NEA_TAP, "SELECT kepid,ra,dec,kepmag,teff,radius,mass FROM keplerstellar "
                       "WHERE st_delivname='q1_q17_dr25_stellar'")
    koi = tap(NEA_TAP, "SELECT kepid,kepoi_name,koi_disposition,koi_period,koi_depth,koi_prad,"
                       "koi_model_snr FROM cumulative")
    print(f"KIC rows {len(kic)}, KOI rows {len(koi)}", file=sys.stderr)
    kois = {}
    for r in koi:
        kois.setdefault(r["kepid"], []).append(r)
    grid = Grid(kic)

    # The candidate table carries no coordinates: join gaia_source for ra/dec/G.
    cand = tap(GAIA_TAP, "SELECT c.source_id,c.gaia_candidate_id,c.gaia_confirmed_id,c.known_system,"
                         "c.origin,c.solution_type,g.ra,g.dec,g.phot_g_mean_mag "
                         "FROM gaiadr4.gaia_exoplanet_candidates AS c "
                         "JOIN gaiadr4.gaia_source AS g ON g.source_id=c.source_id WHERE "
               + box_where("g.ra", "g.dec"))
    trans = tap(GAIA_TAP, "SELECT t.source_id,t.transit_period,t.transit_depth,t.transit_duration,"
                          "g.ra,g.dec,g.phot_g_mean_mag FROM gaiadr4.vari_planetary_transit AS t "
                          "JOIN gaiadr4.gaia_source AS g ON g.source_id=t.source_id WHERE "
                + box_where("g.ra", "g.dec"))
    comp = tap(GAIA_TAP, "SELECT v.source_id,v.period,v.mod_min_mass_ratio,g.ra,g.dec,g.phot_g_mean_mag "
                         "FROM gaiadr4.vari_compact_companion AS v "
                         "JOIN gaiadr4.gaia_source AS g ON g.source_id=v.source_id WHERE "
               + box_where("g.ra", "g.dec"))
    print(f"DR4 in box: candidates {len(cand)}, transits {len(trans)}, compact {len(comp)}", file=sys.stderr)

    matched = []
    for kind, rows in (("exocand", cand), ("gaia_transit", trans), ("compact", comp)):
        for r in rows:
            ra, de = fnum(r.get("ra")), fnum(r.get("dec"))
            if ra is None or de is None:
                continue
            hit = grid.nearest(ra, de, args.radius)
            if hit:
                matched.append((kind, r, hit[0], hit[1]))

    # Orbits and masses for the matched sources, in chunks to keep queries short.
    ids = sorted({m[1]["source_id"] for m in matched})
    orbits, masses = {}, {}
    for k in range(0, len(ids), 200):
        chunk = ",".join(ids[k:k + 200])
        for r in tap(GAIA_TAP, "SELECT source_id,solution_type,period,period_error,eccentricity,"
                               "semi_amplitude_primary,mass_function,significance "
                               f"FROM gaiadr4.nss_two_body_orbit WHERE source_id IN ({chunk})"):
            orbits.setdefault(r["source_id"], []).append(r)
        for r in tap(GAIA_TAP, "SELECT source_id,m1,m2,m2_lower,m2_upper,exoplanet_candidate_hrd_proba,"
                               f"lowmass_candidate_hrd_proba FROM gaiadr4.nss_masses WHERE source_id IN ({chunk})"):
            masses.setdefault(r["source_id"], []).append(r)

    cols = ["kind", "kepid", "sep_arcsec", "gaia_source_id", "gaia_candidate_id", "known_system", "origin",
            "cand_solution_type", "G", "kepmag", "teff", "rstar",
            "gaia_vari_period", "gaia_transit_depth_mmag", "orbit_solution_type", "orbit_period",
            "orbit_ecc", "orbit_K1_kms", "mass_function", "orbit_significance", "m1", "m2", "m2_lower",
            "m2_upper", "p_exoplanet", "p_lowmass", "n_koi", "kois", "period_match_koi"]
    out = os.path.join(args.outdir, "dr4_kepler_xmatch.csv")
    n = 0
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        for kind, r, sep, k in matched:
            sid = r["source_id"]
            ks = kois.get(k["kepid"], [])
            ms = (masses.get(sid) or [{}])[0]
            vari_p = r.get("transit_period") or r.get("period") or ""
            for o in orbits.get(sid) or [{}]:
                # Flag a KOI whose period agrees with the Gaia orbit/vari period (or a 2:1 alias) to 1%.
                pm = []
                for P in (fnum(o.get("period")), fnum(vari_p)):
                    if not P:
                        continue
                    for q in ks:
                        kp = fnum(q["koi_period"])
                        if kp and any(abs(P * f / kp - 1) < 0.01 for f in (0.5, 1, 2)):
                            pm.append(q["kepoi_name"])
                w.writerow({
                    "kind": kind, "kepid": k["kepid"], "sep_arcsec": f"{sep:.2f}", "gaia_source_id": sid,
                    "gaia_candidate_id": r.get("gaia_candidate_id", ""), "known_system": r.get("known_system", ""),
                    "origin": r.get("origin", ""), "cand_solution_type": r.get("solution_type", ""),
                    "G": r.get("phot_g_mean_mag", ""), "kepmag": k.get("kepmag", ""), "teff": k.get("teff", ""),
                    "rstar": k.get("radius", ""), "gaia_vari_period": vari_p,
                    "gaia_transit_depth_mmag": r.get("transit_depth", ""),
                    "orbit_solution_type": o.get("solution_type", ""), "orbit_period": o.get("period", ""),
                    "orbit_ecc": o.get("eccentricity", ""), "orbit_K1_kms": o.get("semi_amplitude_primary", ""),
                    "mass_function": o.get("mass_function", ""), "orbit_significance": o.get("significance", ""),
                    "m1": ms.get("m1", ""), "m2": ms.get("m2", ""), "m2_lower": ms.get("m2_lower", ""),
                    "m2_upper": ms.get("m2_upper", ""), "p_exoplanet": ms.get("exoplanet_candidate_hrd_proba", ""),
                    "p_lowmass": ms.get("lowmass_candidate_hrd_proba", ""), "n_koi": len(ks),
                    "kois": ";".join(f"{q['kepoi_name']}:{q['koi_disposition']}:{q['koi_period']}" for q in ks),
                    "period_match_koi": ";".join(sorted(set(pm))),
                })
                n += 1
    # Counts only: per-star rows stay in the output file, not in the log.
    print(f"matched sources {len(ids)}, rows {n} -> {out}", file=sys.stderr)


if __name__ == "__main__":
    main()
