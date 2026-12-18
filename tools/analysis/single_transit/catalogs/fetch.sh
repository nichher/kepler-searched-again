#!/bin/bash
# Fetch public CDS catalogues (ReadMe + data files) into $1/<id>/. Logs only names and sizes.
set -u
OUT=${1:?outdir}; mkdir -p "$OUT"
# Holczer+2016 Kepler TTV catalogue; Wang+2015 Planet Hunters long-period; Foreman-Mackey+2016 long-period;
# Uehara+2016 single transits; Kawahara & Masuda 2019 single transits; Herman+2019 long-period.
for id in J/ApJS/225/9 J/ApJ/815/127 J/AJ/152/206 J/ApJ/822/2 J/AJ/157/218 J/AJ/157/248; do
  d="$OUT/${id//\//_}"; mkdir -p "$d"
  base="https://cdsarc.cds.unistra.fr/ftp/$id"
  curl -fsSL --retry 3 "$base/ReadMe" -o "$d/ReadMe" || { echo "$id: ReadMe failed"; continue; }
  # data file names: lines of the ReadMe file index "<name> <lrecl> <records> <explanation>"
  awk '/^File Summary/{f=1} f && /^-{10,}/{n++; next} f && n==2 && NF>=3 && $1 ~ /\./{print $1} f && n>=3{exit}' "$d/ReadMe" | while read -r fn; do
    for suf in "" ".gz"; do curl -fsSL --retry 3 "$base/$fn$suf" -o "$d/$fn$suf" && break; done
  done
  echo "$id: $(ls "$d" | wc -l) files, $(du -sh "$d" | cut -f1)"
done
ls -R "$OUT" | head -80
