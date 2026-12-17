#!/usr/bin/env python3
"""Gaia DR3 sources (ra, dec, G, ruwe) within 40" of each star, via GAVO's gaia.dr3lite. Usage: k2_gaiapos.py deep_in.tsv out.csv"""
import csv, sys, time, urllib.parse, urllib.request
stars = list(csv.DictReader(open(sys.argv[1]), delimiter="\t"))
with open(sys.argv[2], "w") as f:
    f.write("epic,source_id,ra,dec,phot_g_mean_mag,ruwe\n")
    for s in stars:
        q = (f"select source_id, ra, dec, phot_g_mean_mag, ruwe from gaia.dr3lite where "
             f"1=contains(point('ICRS', ra, dec), circle('ICRS', {s['ra']}, {s['dec']}, {40/3600}))")
        for i in range(4):
            try:
                url = "https://dc.g-vo.org/tap/sync?" + urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q})
                txt = urllib.request.urlopen(url, timeout=60).read().decode()
                for line in txt.strip().splitlines()[1:]:
                    f.write(s["epic"] + "," + line + "\n")
                break
            except Exception as ex:
                print(s["epic"], "retry", ex, flush=True); time.sleep(10 * (i + 1))
print("done", flush=True)
