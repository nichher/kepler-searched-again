#!/bin/bash
# rd_encrypt.sh OUT PATH... : Roman time-series star-level outputs leave the runner ENCRYPTED only.
# tar.gz -> AES-256-CBC (pbkdf2, fresh random key) -> key RSA-OAEP-SHA256 to keys/cmb_pub.pem (pinned fingerprint).
# OUT/data.tgz.enc, OUT/k.bin.enc, OUT/sha256.txt. On failure OUT holds only ENCRYPT_FAILED.
set -uo pipefail
OUT=${1:?}; shift
PUB=$(dirname "$0")/../keys/cmb_pub.pem
FP=891c848ca55eca43f1e59c2cc7ef9e59901ab8e519322aafcc98c115bd98d7c6
W=$(mktemp -d); trap 'rm -rf "$W"' EXIT
fail() { echo "::error::rd_encrypt: $*"; rm -rf "$OUT"; mkdir -p "$OUT"; echo "$*" > "$OUT/ENCRYPT_FAILED"; exit 1; }
rm -rf "$OUT"; mkdir -p "$OUT"
[ "$(openssl pkey -pubin -in "$PUB" -outform DER | sha256sum | cut -c1-64)" = "$FP" ] || fail "key not pinned"
tar czf "$W/data.tgz" "$@" || fail tar
openssl rand -hex 32 > "$W/k.txt" || fail rand
openssl enc -aes-256-cbc -pbkdf2 -salt -in "$W/data.tgz" -out "$OUT/data.tgz.enc" -pass "file:$W/k.txt" || fail enc
openssl pkeyutl -encrypt -pubin -inkey "$PUB" -pkeyopt rsa_padding_mode:oaep -pkeyopt rsa_oaep_md:sha256 -in "$W/k.txt" -out "$OUT/k.bin.enc" || fail key
rm -f "$W/k.txt"; sha256sum "$W/data.tgz" "$OUT/data.tgz.enc" | sed "s|$W/||" > "$OUT/sha256.txt"
echo "rd_encrypt ok $(stat -c %s "$OUT/data.tgz.enc") bytes"
