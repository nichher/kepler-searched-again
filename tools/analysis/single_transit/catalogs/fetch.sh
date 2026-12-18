#!/bin/bash
# Fetch public VizieR catalogues through TAPVizieR (every table of each catalogue, CSV) into $1/. Logs names/sizes only.
set -u
OUT=${1:?outdir}; mkdir -p "$OUT"
TAP=https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync
q() { curl -sS --retry 3 -o "$2" -w "%{http_code}" --data-urlencode "REQUEST=doQuery" --data-urlencode "LANG=ADQL" \
        --data-urlencode "FORMAT=csv" --data-urlencode "MAXREC=2000000" --data-urlencode "QUERY=$1" "$TAP"; }
# Holczer+2016 Kepler TTVs; Wang+2015 Planet Hunters long-period; Foreman-Mackey+2016; Uehara+2016;
# Kawahara & Masuda 2019; Herman+2019.
for id in J/ApJS/225/9 J/ApJ/815/127 J/AJ/152/206 J/ApJ/822/2 J/AJ/157/218 J/AJ/157/248; do
  st=$(q "SELECT table_name FROM TAP_SCHEMA.tables WHERE table_name LIKE '$id/%'" "$OUT/tables.tmp")
  echo "$id: list HTTP $st"
  tail -n +2 "$OUT/tables.tmp" | tr -d '"\r' | while read -r tn; do
    [ -z "$tn" ] && continue
    f="$OUT/${tn//\//_}.csv"
    s=$(q "SELECT * FROM \"$tn\"" "$f"); echo "  $tn: HTTP $s, $(wc -l < "$f") lines"
  done
done
rm -f "$OUT/tables.tmp"
# fallback probes for diagnosis
for u in "https://cdsarc.cds.unistra.fr/viz-bin/cat/J/ApJS/225/9" "https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/ApJS/225/9"; do
  echo "probe $u: $(curl -s -o /dev/null -w '%{http_code}' "$u")"
done
