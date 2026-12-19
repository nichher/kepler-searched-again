#!/usr/bin/env python3
"""Fetch Gaia DR4 NSS / variability tables for the Kepler field box (public data).
Resumable: skips outputs that already exist. Usage: python3 -I fetch.py OUTDIR"""
import os, sys, time, urllib.parse, urllib.request

TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
BOX = "{ra} BETWEEN 279 AND 302.5 AND {dec} BETWEEN 36 AND 53"
B = BOX.format(ra="t.ra", dec="t.dec")
BG = BOX.format(ra="g.ra", dec="g.dec")

Q = {
 "nss_two_body_orbit": "SELECT t.source_id,t.solution_id,t.solution_type,t.subtype,t.ra,t.dec,t.period,t.period_error,"
  "t.t_periastron,t.t_periastron_error,t.eccentricity,t.eccentricity_error,t.inclination,t.inclination_error,"
  "t.arg_periastron,t.semi_major_axis,t.semi_major_axis_error,t.parallax,t.parallax_error,t.mass_function,"
  "t.semi_amplitude_primary,t.semi_amplitude_primary_error,t.semi_amplitude_secondary,t.mass_ratio,"
  "t.center_of_mass_velocity,t.significance,t.gof,t.efficiency,t.bootstrap_probability,t.eclipse_time_primary,"
  "t.eclipse_duration_primary,t.eclipse_time_secondary,t.rv_n_good_obs_primary,t.astrometric_n_good_obs_al,t.flags,"
  "t.a_thiele_innes,t.b_thiele_innes,t.f_thiele_innes,t.g_thiele_innes FROM gaiadr4.nss_two_body_orbit AS t WHERE " + B,
 "nss_acceleration_astro": "SELECT t.source_id,t.solution_type,t.ra,t.dec,t.parallax,t.significance,t.acceleration_ra,"
  "t.acceleration_dec,t.acceleration_ra_error,t.acceleration_dec_error,t.acceleration_rho,t.derivative_acceleration_ra,"
  "t.derivative_acceleration_dec,t.ruwe,t.gof,t.flags FROM gaiadr4.nss_acceleration_astro AS t WHERE " + B,
 "nss_multiple_orbits": "SELECT t.source_id,t.solution_type,t.ra,t.dec,t.period,t.period_error,t.period2,t.period2_error,"
  "t.eccentricity,t.eccentricity2,t.semi_major_axis,t.semi_major_axis2,t.inclination,t.inclination2,t.semi_amplitude_primary,"
  "t.semi_amplitude_primary2,t.significance,t.parallax FROM gaiadr4.nss_multiple_orbits AS t WHERE " + B,
 "rvs_two_body_orbit": "SELECT t.*,g.ra,g.dec FROM gaiadr4.rvs_two_body_orbit AS t JOIN gaiadr4.gaia_source AS g "
  "ON g.source_id=t.source_id WHERE " + BG,
 "nss_masses": "SELECT t.source_id,t.solution_id,t.m1,t.m1_lower,t.m1_upper,t.m2,t.m2_lower,t.m2_upper,t.fluxratio,"
  "t.combination_method,t.flag,t.exoplanet_candidate_hrd_proba,t.lowmass_candidate_hrd_proba,g.ra,g.dec "
  "FROM gaiadr4.nss_masses AS t JOIN gaiadr4.gaia_source AS g ON g.source_id=t.source_id WHERE " + BG,
 "vari_eclipsing_binary": "SELECT t.*,g.ra,g.dec FROM gaiadr4.vari_eclipsing_binary AS t JOIN gaiadr4.gaia_source AS g "
  "ON g.source_id=t.source_id WHERE " + BG,
 "nss_resolved_pair": "SELECT t.source_id,t.source_id_secondary,t.solution_type,t.ra_primary,t.dec_primary,t.separation,"
  "t.separation_au,t.position_angle,t.parallax,t.parallax_significance,t.pmra_diff,t.pmdec_diff,t.pmra_diff_error,"
  "t.pmdec_diff_error,t.curvature_relative_motion_significance,t.total_mass_from_separation_au,t.physical_flags,t.flags "
  "FROM gaiadr4.nss_resolved_pair AS t WHERE " + BOX.format(ra="t.ra_primary", dec="t.dec_primary"),
}


def run(q, out, tries=3):
    d = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}).encode()
    for i in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(TAP, data=d), timeout=900) as r:
                txt = r.read()
            if txt.lstrip().startswith(b"<"):
                raise RuntimeError(txt[:400].decode("utf-8", "replace"))
            open(out + ".tmp", "wb").write(txt)
            os.replace(out + ".tmp", out)
            return len(txt.splitlines()) - 1
        except Exception as e:
            print("  retry", i, type(e).__name__, str(e)[:300], flush=True)
            time.sleep(10 * (i + 1))
    return None


if __name__ == "__main__":
    od = sys.argv[1]
    names = sys.argv[2:] or list(Q)
    for n in names:
        out = os.path.join(od, n + ".csv")
        if os.path.exists(out):
            print(n, "exists"); continue
        t = time.time()
        q = Q[n]
        rac = "t.ra_primary" if n == "nss_resolved_pair" else ("g.ra" if " g.ra" in q.split("WHERE")[-1] or "g.ra BETWEEN" in q else "t.ra")
        parts = []
        tot = 0
        ok = True
        for a in range(279, 303):  # 1-degree RA strips: sync TAP caps results at 50000 rows
            b = min(a + 1, 302.5)
            qq = q.replace(f"{rac} BETWEEN 279 AND 302.5", f"{rac} >= {a} AND {rac} < {b}")
            assert qq != q, n
            pf = out + f".part{a}"
            if not os.path.exists(pf):
                k = run(qq, pf)
                if k is None: ok = False; break
                if k >= 50000: print("  WARNING strip", a, "hit 50000 cap", flush=True)
            parts.append(pf)
        if not ok:
            print(n, "FAILED", flush=True); continue
        with open(out + ".tmp", "w") as fo:
            for i, pf in enumerate(parts):
                L = open(pf).read().splitlines()
                if not L: continue
                fo.write("\n".join(L if i == 0 else L[1:]) + "\n"); tot += len(L) - 1
        os.replace(out + ".tmp", out)
        for pf in parts: os.remove(pf)
        print(n, tot, "rows", round(time.time() - t), "s", flush=True)
