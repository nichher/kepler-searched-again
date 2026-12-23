#!/bin/bash
# run.sh OUT TMP LISTS WORKERS  - every pair not finished yet, in the fixed order. Start again with the same line after a stop.
set -u; HERE=$(cd "$(dirname "$0")" && pwd); O=$(realpath -m "$1")/; T=$(realpath -m "$2")/; LISTS=$3; W=${4:-6}; PY=${PY:-python3}; WIN=${WIN:-/mnt/c}; MIN=${MIN:-14}
mkdir -p "$O/res" "$O/stamps" "$O/src" "$T" "$O/gaia"; cp "$HERE/ngc_s.csv" "$O/"
export HP_HOME="$O" HP_TMP="$T" HP_GAIA="$O/gaia" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
find "$T" -maxdepth 1 -type f \( -name '*.fz' -o -name '*.part' -o -name '*.json' \) -delete      # scans left over from a stopped run
free_gb(){ df -BG --output=avail "$WIN" | tail -1 | tr -dc 0-9; }; export -f free_gb; export WIN MIN PY HERE
"$PY" "$HERE/gaiaall.py" 180 0 180 >> "$O/gaia.log" 2>&1 || echo "star catalogue incomplete, pairs will fetch what they need"
"$PY" "$HERE/gaiadeep.py" >> "$O/gaia.log" 2>&1 || echo "long star list incomplete, pairs will fetch what they need"
one(){ [ "$(free_gb)" -lt "$MIN" ] && { echo "stopped: less than $MIN GB free"; exit 255; }     # 255 makes xargs stop
  [ -e "$HP_HOME/res/$3.json" ] && return 0; grep -qx "$3" "$HERE/done.txt" 2>/dev/null && return 0
  nice "$PY" -u "$HERE/do.py" "$HERE/$1" "$2" $(($2+1)) >> "$HP_HOME/log.$1.txt" 2>&1; return 0; }; export -f one
for L in $LISTS; do tail -n +2 "$HERE/$L" | cut -d, -f1 | awk -v l="$L" '{print l, NR-1, $1}' | xargs -P "$W" -L 1 bash -c 'one "$0" "$1" "$2"' || { echo "stopped at $L"; break; }; done
for L in $LISTS; do "$PY" "$HERE/recheck.py" "$HERE/$L" >> "$O/recheck.log.txt" 2>&1; done
echo "finished pairs: $(ls "$O/res" | grep -c json)   dropped or failed lines: $(cat "$O/failed.txt" 2>/dev/null | wc -l)"
