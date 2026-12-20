#!/bin/bash
# vl_collect.sh : decrypt the live vetting's results (scripts/vet_live.sh, encrypted since 2026-12-20) into a local
# mirror. Needs the private key that matches keys/cmb_pub.pem (VL_PRIV, default /home/claude/revet_all/key/revet_priv.pem);
# run it only where that key may be, never on a runner. Never prints key material or star-level data.
#   scripts/vl_collect.sh OUTDIR [BRANCH]       from the repo's origin BRANCH (default vet-live): every
#                                               out/<stage>/<pod>/bNNNN.csv.enc (+ .csv.key, .st) -> OUTDIR/out/<key>.csv;
#                                               old plaintext out/<key>.csv (published before encryption) copied as is
#   scripts/vl_collect.sh --local SRC OUTDIR    the same for a local-mode tree (VL_LOCAL_OUT=SRC of vet_live.sh)
# Each decrypted CSV is checked against the sha256 in its plain status file (.st). Idempotent: a CSV already in
# OUTDIR with the right sha256 is skipped. Ends with "collected: N decrypted, P plaintext, S skipped, F failed".
set -euo pipefail
K=${VL_PRIV:-/home/claude/revet_all/key/revet_priv.pem}
[ -r "$K" ] || { echo "vl_collect: private key not readable (set VL_PRIV)" >&2; exit 2; }
W=$(mktemp -d); trap 'rm -rf "$W"' EXIT
nd=0; np=0; ns=0; nf=0
dec() {   # dec KEY ENCFILE KEYFILE STFILE OUTCSV
  local key=$1 want got
  want=$(tr ' ' '\n' < "$4" | sed -n 's/^sha256=//p')
  if [ -f "$5" ] && [ -n "$want" ] && [ "$(sha256sum < "$5" | cut -c1-64)" = "$want" ]; then ns=$((ns + 1)); return 0; fi
  if ! openssl pkeyutl -decrypt -inkey "$K" -pkeyopt rsa_padding_mode:oaep -pkeyopt rsa_oaep_md:sha256 -in "$3" -out "$W/k.txt" 2>/dev/null ||
     ! openssl enc -d -aes-256-cbc -pbkdf2 -in "$2" -out "$W/d.csv" -pass "file:$W/k.txt" 2>/dev/null; then
    rm -f "$W/k.txt"; echo "$key: DECRYPTION FAILED" >&2; nf=$((nf + 1)); return 0; fi
  rm -f "$W/k.txt"; got=$(sha256sum < "$W/d.csv" | cut -c1-64)
  if [ -n "$want" ] && [ "$want" != "$got" ]; then echo "$key: SHA256 MISMATCH after decryption" >&2; nf=$((nf + 1)); return 0; fi
  mkdir -p "$(dirname "$5")"; mv "$W/d.csv" "$5"; nd=$((nd + 1))
}
if [ "${1:-}" = --local ]; then
  S=${2:?usage: vl_collect.sh --local SRC OUTDIR}; O=${3:?outdir}
  while IFS= read -r f; do
    key=${f#out/}; key=${key%.csv.enc}
    dec "$key" "$S/$f" "$S/out/$key.csv.key" "$S/out/$key.st" "$O/out/$key.csv"
  done < <(cd "$S" && find out -name '*.csv.enc' | sort)
  while IFS= read -r f; do mkdir -p "$O/$(dirname "$f")"; cmp -s "$S/$f" "$O/$f" || { cp "$S/$f" "$O/$f"; np=$((np + 1)); }
  done < <(cd "$S" && find out -name '*.csv' | sort)
else
  O=${1:?usage: vl_collect.sh OUTDIR [BRANCH] | --local SRC OUTDIR}; B=${2:-vet-live}
  git fetch -q --depth=1 origin "+$B:refs/vlc/live"
  git ls-tree -r refs/vlc/live -- out/ > "$W/tree"
  # plaintext CSVs: copy (public anyway)
  awk '$4 ~ /\.csv$/ {print $3, $4}' "$W/tree" | while read -r sha p; do
    [ -f "$O/$p" ] && [ "$(git hash-object "$O/$p")" = "$sha" ] && continue
    mkdir -p "$O/$(dirname "$p")"; git cat-file blob "$sha" > "$O/$p"; echo plain
  done > "$W/np"; np=$(wc -l < "$W/np")
  while read -r _ _ sha p; do
    key=${p#out/}; key=${key%.csv.enc}
    git cat-file blob "$sha" > "$W/e.enc"
    git cat-file blob "refs/vlc/live:out/$key.csv.key" > "$W/e.key" 2>/dev/null || { echo "$key: no .csv.key" >&2; nf=$((nf + 1)); continue; }
    git cat-file blob "refs/vlc/live:out/$key.st" > "$W/e.st" 2>/dev/null || : > "$W/e.st"
    dec "$key" "$W/e.enc" "$W/e.key" "$W/e.st" "$O/out/$key.csv"
  done < <(awk -F'\t' '$2 ~ /\.csv\.enc$/' "$W/tree" | tr '\t' ' ')
fi
echo "collected: $nd decrypted, $np plaintext, $ns skipped, $nf failed"
[ "$nf" = 0 ]
