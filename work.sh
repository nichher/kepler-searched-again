#!/bin/bash
# open | work SECONDS | pack STATE_NAME | final     (inputs and outputs encrypted; the log shows counts only)
set -uo pipefail; umask 077; E=$RUNNER_TEMP/e; Q=$RUNNER_TEMP/q; P=$RUNNER_TEMP/parcel; C=$PWD; . "$C/run.conf"; mkdir -p "$E" "$Q" "$P"
seal() {   # seal NAME DIR ITEMS...  -> parcel/NAME/{data.enc,k.enc,sha256}
  local o=$P/$1 d=$2; shift 2; rm -rf "$o"; mkdir -p "$o"; openssl rand -hex 32 > "$E/k"; tar cf - -C "$d" "$@" | tee >(sha256sum | cut -c1-64 > "$o/sha256") | openssl enc -aes-256-cbc -pbkdf2 -salt -out "$o/data.enc" -pass "file:$E/k" && openssl pkeyutl -encrypt -pubin -inkey "${PUB:-$C/keys/cmb_pub.pem}" -pkeyopt rsa_padding_mode:oaep -pkeyopt rsa_oaep_md:sha256 -in "$E/k" -out "$o/k.enc"; local r=$?; rm -f "$E/k"; sleep 1; return $r; }
unseal() { openssl pkeyutl -decrypt -inkey "$E/eph.pem" -pkeyopt rsa_padding_mode:oaep -pkeyopt rsa_oaep_md:sha256 -in "$1" -out "$E/k" && openssl enc -d -aes-256-cbc -pbkdf2 -in "$2" -pass "file:$E/k" | tar xf - -C "$Q"; local r=$?; rm -f "$E/k"; return $r; }
case "$1" in
key) [ "$ACTION" = go ] || { echo "ACTION=$ACTION: nothing to do"; exit 1; }; openssl genpkey -algorithm RSA -pkeyopt rsa_keygen_bits:3072 -out "$E/eph.pem" 2>/dev/null; openssl pkey -in "$E/eph.pem" -pubout -out "$RUNNER_TEMP/eph_pub.pem";;
open) D=vd/$GITHUB_RUN_ID; for i in $(seq 90); do git fetch -q --depth 1 origin queue-fetch-drop 2>/dev/null && git cat-file -e "FETCH_HEAD:$D/READY" 2>/dev/null && break; [ "$i" = 90 ] && { echo "no inputs"; exit 1; }; sleep 20; done
  mkdir "$E/in"; git archive FETCH_HEAD "$D" | tar x -C "$E/in" --strip-components=2; unseal "$E/in/k.enc" "$E/in/in.enc" || exit 1
  if [ -n "$STATE_RUN" ]; then a=$(gh api "repos/$GITHUB_REPOSITORY/actions/runs/$STATE_RUN/artifacts?per_page=100" --jq '[.artifacts[]|select(.name|startswith("state-"))]|sort_by(.created_at)|last|.id'); gh api "repos/$GITHUB_REPOSITORY/actions/artifacts/$a/zip" > "$E/s.zip" && unzip -q "$E/s.zip" -d "$E/s" && unseal "$E/in/state.k.enc" "$E/s/data.enc" || exit 1; fi
  rm -rf "$E/in" "$E/s" "$E/s.zip" "$E/eph.pem"; [ -f "$Q/job/drive.py" ] && echo opened;;
work) [ -f "$Q/w/ALLDONE" ] || [ -f "$Q/w/STOP" ] || [ -f "$Q/ENDED" ] && exit 0; cd "$Q" || exit 1; touch status.txt; tail -n 0 -f status.txt & t=$!; STOP_AT=$(( $(date +%s) + $2 )) python3 job/drive.py > "$Q/w.err" 2>&1; r=$?; sleep 2; kill $t; [ $r = 0 ] || [ $r = 74 ] || { echo "ended with code $r"; touch "$Q/ENDED"; }; cp w.err w/driver.err 2>/dev/null; df -h . | tail -1; exit 0;;
pack) cp "$Q/status.txt" "$Q/w/" 2>/dev/null; seal state "$Q" w && ls -l "$P/state" | awk '{ print $5, $9 }'
  mkdir -p "$Q/text"; cp "$Q"/w/printed_*.txt "$Q"/w/net.tsv "$Q"/w/sums.txt "$Q"/w/STOP "$Q"/w/driver.err "$Q/status.txt" "$Q/text/" 2>/dev/null; seal text "$Q" text;;
final) [ -f "$Q/w/ALLDONE" ] || { echo "not finished"; exit 0; }; seal open "$Q" parcel_open && seal closed "$Q" parcel_sealed && echo "final=1" >> "$GITHUB_OUTPUT";;
esac
